!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Post-SCF finite-system spectral localizers and analytic AO position export.
!> \author Thomas D. Kuehne, tkuehne@cp2k.org
! **************************************************************************************************
MODULE qs_spectral_localizer
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE bibliography,                    ONLY: Dixon2023,&
                                              Doll2025,&
                                              Loring2015,&
                                              Wong2026
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              pbc_stable,&
                                              use_perd_none,&
                                              use_perd_xy,&
                                              use_perd_xyz,&
                                              use_perd_xz,&
                                              use_perd_yz
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_get_info, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_dbcsr_output,                 ONLY: cp_dbcsr_write_sparse_matrix
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE cp_realspace_grid_cube,          ONLY: cp_pw_to_cube
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_evaluate
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: do_method_gapw,&
                                              do_method_gpw
   USE input_section_types,             ONLY: section_get_ivals,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_types,                    ONLY: kpoint_type
   USE kubo_projected,                  ONLY: projected_eigensystem
   USE localizer_sparse_inertia,        ONLY: sparse_inertia_type
   USE localizer_sparse_pfaffian,       ONLY: sparse_z2_evaluate
   USE mathconstants,                   ONLY: twopi
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_list_types,             ONLY: particle_list_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_finite_ao,                    ONLY: finite_ao_positions,&
                                              finite_ao_soc
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_localizer_torus,              ONLY: cell_coordinates,&
                                              localizer_torus_operators,&
                                              torus_metric_twists
   USE qs_moments,                      ONLY: build_berry_moment_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_subsys_types,                 ONLY: qs_subsys_get,&
                                              qs_subsys_type
   USE reference_manager,               ONLY: cite_reference
   USE spectral_localizer,              ONLY: localizer_3d_matrix_evaluate,&
                                              localizer_geometry,&
                                              localizer_matrix_evaluate
   USE spectral_localizer_bloch,        ONLY: localizer_flatten_bloch
   USE spectral_localizer_dbcsr,        ONLY: localizer_ao_operators,&
                                              localizer_dbcsr_3d_build,&
                                              localizer_dbcsr_build,&
                                              localizer_dbcsr_check,&
                                              localizer_dbcsr_dense,&
                                              localizer_dbcsr_pencil,&
                                              localizer_dbcsr_release,&
                                              localizer_matrix_type
   USE spectral_localizer_flatten,      ONLY: localizer_flatten_checked
   USE spectral_localizer_sparse,       ONLY: localizer_sparse_evaluate
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_spectral_localizer'
   PUBLIC :: qs_scf_post_localizer

CONTAINS

! **************************************************************************************************
!> \brief Export finite AO positions and optionally evaluate localizers after SCF.
!> \param qs_env Converged Quickstep environment
! **************************************************************************************************
   SUBROUTINE qs_scf_post_localizer(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_scf_post_localizer'
      CHARACTER(LEN=1), PARAMETER                        :: axes(3) = ['X', 'Y', 'Z']
      INTEGER, PARAMETER :: plane_periodicity(3) = [use_perd_xy, use_perd_xz, use_perd_yz]

      CHARACTER(LEN=256)                                 :: cube_name
      COMPLEX(KIND=dp), ALLOCATABLE                      :: local_dense(:, :), metric_dense(:, :)
      INTEGER :: after, axis, directions(3), formulation, geometry_status, handle, ie, ik, &
         invariant, ip, iw, max_ao, modes, n, nao, ndim, nposition, order, output_unit, &
         pfaffian_memory, plane, poisson_periodic, solver, solver_handle, spin_channel, status, &
         topology
      INTEGER(int_8)                                     :: pfaffian_fill, pfaffian_peak
      INTEGER, ALLOCATABLE                               :: cols(:), rows(:)
      INTEGER, POINTER                                   :: grid(:)
      LOGICAL :: active, aii, cubes, do_kpoints, do_soc, explicit_scale, flatten, geometry, &
         omit_headers, periodic_localizer, periodic_metric, print_position, print_soc, tensor, &
         time_reversal, torus, valid
      REAL(dp) :: build_energy, electronic_gap(2), eps_electronic_gap, eps_flattening, &
         flatten_residuals(4), flatten_scale, fraction, geometry_sigma, geometry_weight, &
         local_point(3), pfaffian_residual, physical_ratio
      REAL(dp), ALLOCATABLE                              :: fields(:, :, :), weights(:, :)
      REAL(KIND=dp)                                      :: eps_gap, eps_metric, gap, gap_upper, &
                                                            matrix_tolerance, metric_ratio
      REAL(KIND=dp), ALLOCATABLE                         :: sparse_a(:), sparse_b(:), &
                                                            sparse_identity(:)
      REAL(KIND=dp), POINTER                             :: energies(:), kappas(:), point(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), POINTER                        :: cosines(:), image_matrices(:, :), &
                                                            matrix_ks(:), matrix_s(:), &
                                                            positions(:), soc_matrices(:, :), &
                                                            twists(:)
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(localizer_matrix_type)                        :: localizer, metric, physical_h(1), &
                                                            physical_metric
      TYPE(localizer_matrix_type), ALLOCATABLE           :: operators(:)
      TYPE(localizer_matrix_type), POINTER               :: flat_hamiltonian
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), POINTER            :: sab_orb(:)
      TYPE(section_vals_type), POINTER                   :: cube_section, input, section
      TYPE(sparse_inertia_type)                          :: statistics

      CALL timeset(routineN, handle)
      NULLIFY (input, section, cell, dft_control, para_env, sab_orb, matrix_ks, matrix_s, &
               positions, soc_matrices, energies, kappas, point, cosines, flat_hamiltonian)
      CALL get_qs_env(qs_env, input=input)
      section => section_vals_get_subs_vals(input, 'PROPERTIES%SPECTRAL_LOCALIZER')
      CALL section_vals_val_get(section, '_SECTION_PARAMETERS_', l_val=active)
      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      print_position = BTEST(cp_print_key_should_output(logger%iter_info, input, &
                                                        'DFT%PRINT%AO_MATRICES/POSITION'), cp_p_file)
      print_soc = BTEST(cp_print_key_should_output(logger%iter_info, input, &
                                                   'DFT%PRINT%AO_MATRICES/SOC'), cp_p_file)
      IF (.NOT. active .AND. .NOT. print_position .AND. .NOT. print_soc) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL get_qs_env(qs_env, cell=cell, do_kpoints=do_kpoints, dft_control=dft_control, &
                      matrix_s_kp=image_matrices, para_env=para_env, sab_orb=sab_orb)
      matrix_s => image_matrices(:, 1)
      CALL section_vals_val_get(section, 'FORMULATION', i_val=formulation)
      periodic_localizer = active .AND. formulation == 1
      IF ((print_position .OR. print_soc) .AND. (ANY(cell%perd /= 0) .OR. do_kpoints)) THEN
         CPABORT('AO_MATRICES POSITION/SOC requires finite systems without KPOINTS.')
      END IF
      IF (do_kpoints .AND. .NOT. periodic_localizer) THEN
         CPABORT('Explicit KPOINTS require FORMULATION PERIODIC for localizers.')
      END IF
      IF (.NOT. periodic_localizer .AND. ANY(cell%perd /= 0)) THEN
         CPABORT('AO position/localizer requires PERIODIC NONE without KPOINTS.')
      END IF
      CALL section_vals_val_get(section, 'DIMENSION', i_val=ndim)
      IF (ndim /= 2 .AND. ndim /= 3) THEN
         CPABORT('SPECTRAL_LOCALIZER DIMENSION must be 2 or 3.')
      END IF
      CALL section_vals_val_get(section, 'PLANE', i_val=plane, explicit=explicit_scale)
      IF (active .AND. ndim == 3 .AND. explicit_scale) THEN
         CPABORT('PLANE is only valid for DIMENSION 2.')
      END IF
      CALL section_vals_val_get(section, 'MP_GRID', i_vals=grid, explicit=explicit_scale)
      IF (ANY(grid < 1)) CPABORT('SPECTRAL_LOCALIZER MP_GRID must be positive.')
      IF (.NOT. periodic_localizer .AND. explicit_scale) THEN
         CPABORT('SPECTRAL_LOCALIZER MP_GRID requires FORMULATION PERIODIC.')
      END IF
      IF (ANY(grid /= 1 .AND. cell%perd == 0)) THEN
         CPABORT('Localizer MP_GRID must be one in nonperiodic directions.')
      END IF
      torus = periodic_localizer .AND. (do_kpoints .OR. ANY(grid /= 1))
      directions = [1, 2, 3]
      IF (ndim == 2) THEN
         SELECT CASE (plane)
         CASE (1)
            directions(:2) = [1, 2]
         CASE (2)
            directions(:2) = [1, 3]
         CASE (3)
            directions(:2) = [2, 3]
         END SELECT
      END IF
      CALL section_vals_val_get(input, 'DFT%POISSON%PERIODIC', i_val=poisson_periodic)
      IF (periodic_localizer) THEN
         IF (ndim == 3) THEN
            IF (ANY(cell%perd == 0) .OR. poisson_periodic /= use_perd_xyz) THEN
               CPABORT('PERIODIC DIMENSION 3 requires CELL and POISSON PERIODIC XYZ.')
            END IF
         ELSE
            IF (COUNT(cell%perd /= 0) /= 2 .OR. ANY(cell%perd(directions(:2)) == 0)) THEN
               CALL cp_abort(__LOCATION__, &
                             'PERIODIC localizer requires two periodic CELL axes matching PLANE.')
            END IF
            IF (poisson_periodic /= plane_periodicity(plane)) THEN
               CALL cp_abort(__LOCATION__, &
                             'PERIODIC localizer requires matching CELL and POISSON periodicity.')
            END IF
         END IF
         CALL section_vals_val_get(section, 'KAPPA', explicit=explicit_scale)
         IF (explicit_scale) CPABORT('Use ETA, not KAPPA, for FORMULATION PERIODIC.')
      ELSE IF (active .AND. poisson_periodic /= use_perd_none) THEN
         CPABORT('SPECTRAL_LOCALIZER requires POISSON PERIODIC NONE.')
      END IF
      IF (active .AND. .NOT. periodic_localizer) THEN
         CALL section_vals_val_get(section, 'ETA', explicit=explicit_scale)
         IF (explicit_scale) CPABORT('Use KAPPA, not ETA, for FORMULATION FINITE.')
      END IF
      SELECT CASE (dft_control%qs_control%method_id)
      CASE (do_method_gpw, do_method_gapw)
      CASE DEFAULT
         CPABORT('AO position/localizer currently supports GPW and GAPW only.')
      END SELECT
      IF (active) THEN
         CALL section_vals_val_get(section, 'SOLVER', i_val=solver)
         CALL section_vals_val_get(section, 'QUANTUM_GEOMETRY', l_val=geometry)
         CALL section_vals_val_get(section, 'PERIODIC_METRIC', l_val=periodic_metric)
         IF (periodic_metric .AND. (.NOT. geometry .OR. .NOT. periodic_localizer)) THEN
            CPABORT('PERIODIC_METRIC requires periodic QUANTUM_GEOMETRY.')
         END IF
         cube_section => section_vals_get_subs_vals(section, 'GEOMETRY_CUBES')
         cubes = BTEST(cp_print_key_should_output(logger%iter_info, cube_section, ''), cp_p_file)
         modes = 0
         tensor = .FALSE.
         IF (cubes) THEN
            CALL section_vals_val_get(cube_section, 'LEADING_MODES', i_val=modes)
            CALL section_vals_val_get(cube_section, 'METRIC_TENSOR', l_val=tensor)
            IF (tensor .AND. periodic_localizer .AND. .NOT. periodic_metric) THEN
               CPABORT('For a periodic METRIC_TENSOR enable PERIODIC_METRIC.')
            END IF
            IF (.NOT. geometry .OR. dft_control%qs_control%method_id /= do_method_gpw) THEN
               CPABORT('GEOMETRY_CUBES requires GPW and QUANTUM_GEOMETRY.')
            END IF
            CALL section_vals_val_get(cube_section, 'FILENAME', c_val=cube_name)
            IF (cube_name(1:1) == '=') THEN
               CPABORT('GEOMETRY_CUBES needs a filename prefix.')
            END IF
            IF (ANY(section_get_ivals(cube_section, 'STRIDE') < 1)) THEN
               CPABORT('Invalid cube stride.')
            END IF
         END IF
         IF (geometry .AND. (ndim /= 2 .OR. solver /= 0)) THEN
            CPABORT('QUANTUM_GEOMETRY requires DIMENSION 2 and SOLVER DENSE.')
         END IF
         CALL section_vals_val_get(section, 'INVARIANT', i_val=topology)
         aii = topology == 1
         IF (ndim == 3 .AND. .NOT. aii) CPABORT('DIMENSION 3 requires INVARIANT Z2.')
         IF (ndim == 3 .AND. solver /= 0) THEN
            CPABORT('The 3D determinant path requires SOLVER DENSE.')
         END IF
         CALL section_vals_val_get(section, 'PFAFFIAN_MEMORY', i_val=pfaffian_memory)
         IF (pfaffian_memory <= 0) CPABORT('PFAFFIAN_MEMORY must be positive.')
         IF (.NOT. qs_env%scf_convergence_available .OR. .NOT. qs_env%scf_converged) THEN
            CPABORT('SPECTRAL_LOCALIZER requires a converged SCF calculation.')
         END IF
         CALL cite_reference(Dixon2023)
         IF (periodic_localizer) CALL cite_reference(Doll2025)
         CALL dbcsr_get_info(matrix_s(1)%matrix, nfullrows_total=nao)
         CALL section_vals_val_get(section, 'MAX_AO', i_val=max_ao)
         IF (max_ao < 1 .OR. nao > max_ao) THEN
            CPABORT('SPECTRAL_LOCALIZER exceeds the MAX_AO limit.')
         END IF
         DO axis = 1, 3
            IF (grid(axis) > max_ao/nao) THEN
               CPABORT('SPECTRAL_LOCALIZER torus exceeds the MAX_AO limit.')
            END IF
            nao = nao*grid(axis)
         END DO
      END IF

      IF (periodic_localizer .AND. .NOT. torus) THEN
         CALL periodic_ao_moments(qs_env, directions(:ndim), cosines, positions)
      ELSE IF (.NOT. periodic_localizer .AND. (active .OR. print_position)) THEN
         CALL finite_ao_positions(qs_env, positions)
      END IF
      IF (print_position) THEN
         CALL section_vals_val_get(input, 'DFT%PRINT%AO_MATRICES%NDIGITS', i_val=after)
         CALL section_vals_val_get(input, 'DFT%PRINT%AO_MATRICES%OMIT_HEADERS', l_val=omit_headers)
         after = MIN(MAX(after, 1), 16)
         DO axis = 1, 3
            iw = cp_print_key_unit_nr(logger, input, 'DFT%PRINT%AO_MATRICES/POSITION', &
                                      extension='.Log', middle_name=axes(axis))
            IF (iw > 0 .AND. .NOT. omit_headers) THEN
               WRITE (iw, '(A)') 'AO POSITION '//axes(axis)//' [bohr]; coordinate origin; covariant AO matrix'
            END IF
            CALL cp_dbcsr_write_sparse_matrix(positions(axis)%matrix, 4, after, qs_env, para_env, &
                                              output_unit=iw, omit_headers=omit_headers)
            CALL cp_print_key_finished_output(iw, logger, input, 'DFT%PRINT%AO_MATRICES/POSITION')
         END DO
      END IF
      IF (print_soc) THEN
         CALL finite_ao_soc(qs_env, soc_matrices)
         CALL section_vals_val_get(input, 'DFT%PRINT%AO_MATRICES%NDIGITS', i_val=after)
         CALL section_vals_val_get(input, 'DFT%PRINT%AO_MATRICES%OMIT_HEADERS', l_val=omit_headers)
         after = MIN(MAX(after, 1), 16)
         DO axis = 1, 3
            iw = cp_print_key_unit_nr(logger, input, 'DFT%PRINT%AO_MATRICES/SOC', &
                                      extension='.Log', middle_name='SOC_'//axes(axis))
            IF (iw > 0 .AND. .NOT. omit_headers) THEN
               WRITE (iw, '(A)') 'AO SOC '//axes(axis)//' [hartree]; real antisymmetric component; multiply by i'
            END IF
            CALL cp_dbcsr_write_sparse_matrix(soc_matrices(axis, 1)%matrix, 4, after, qs_env, para_env, &
                                              output_unit=iw, omit_headers=omit_headers)
            CALL cp_print_key_finished_output(iw, logger, input, 'DFT%PRINT%AO_MATRICES/SOC')
         END DO
      END IF
      IF (.NOT. active) THEN
         IF (ASSOCIATED(positions)) CALL dbcsr_deallocate_matrix_set(positions)
         IF (ASSOCIATED(soc_matrices)) CALL dbcsr_deallocate_matrix_set(soc_matrices)
         CALL timestop(handle)
         RETURN
      END IF

      IF (aii .AND. ndim == 2) CALL cite_reference(Wong2026)
      IF (ndim == 3) CALL cite_reference(Loring2015)
      CALL section_vals_val_get(section, 'SOC', l_val=do_soc)
      CALL section_vals_val_get(section, 'TIME_REVERSAL', l_val=time_reversal)
      CALL section_vals_val_get(section, 'SPIN_CHANNEL', i_val=spin_channel)
      IF (aii .AND. (.NOT. do_soc .OR. .NOT. time_reversal)) THEN
         CPABORT('SPECTRAL_LOCALIZER INVARIANT Z2 requires SOC T and TIME_REVERSAL T.')
      END IF
      CALL get_qs_env(qs_env, matrix_ks_kp=image_matrices)
      matrix_ks => image_matrices(:, 1)
      IF (spin_channel < 1 .OR. spin_channel > SIZE(matrix_ks)) THEN
         CPABORT('SPECTRAL_LOCALIZER SPIN_CHANNEL is unavailable.')
      END IF
      IF (do_soc .AND. (SIZE(matrix_ks) /= 1 .OR. spin_channel /= 1)) THEN
         CPABORT('Localizer SOC requires restricted SCF and SPIN_CHANNEL 1.')
      END IF
      CALL section_vals_val_get(section, 'ENERGY', r_vals=energies)
      IF (periodic_localizer) THEN
         CALL section_vals_val_get(section, 'ETA', r_vals=kappas)
      ELSE
         CALL section_vals_val_get(section, 'KAPPA', r_vals=kappas)
      END IF
      IF (.NOT. ALL(ieee_is_finite(energies)) .OR. .NOT. ALL(ieee_is_finite(kappas))) THEN
         CPABORT('SPECTRAL_LOCALIZER requires finite ENERGY and KAPPA/ETA.')
      END IF
      IF (ANY(kappas <= 0.0_dp)) THEN
         CPABORT('SPECTRAL_LOCALIZER requires positive KAPPA/ETA.')
      END IF
      CALL section_vals_val_get(section, 'EPS_GAP', r_val=eps_gap)
      CALL section_vals_val_get(section, 'EPS_METRIC', r_val=eps_metric)
      CALL section_vals_val_get(section, 'MATRIX_TOLERANCE', r_val=matrix_tolerance)
      IF (.NOT. ALL(ieee_is_finite([eps_gap, eps_metric, matrix_tolerance]))) THEN
         CPABORT('SPECTRAL_LOCALIZER requires finite numerical tolerances.')
      END IF
      IF (eps_gap < 0.0_dp .OR. eps_metric <= 0.0_dp .OR. eps_metric >= 1.0_dp .OR. &
          matrix_tolerance <= 0.0_dp .OR. matrix_tolerance >= 1.0_dp) THEN
         CPABORT('Invalid localizer EPS_GAP, EPS_METRIC or MATRIX_TOLERANCE.')
      END IF
      CALL section_vals_val_get(section, 'SPECTRAL_FLATTENING', l_val=flatten)
      CALL section_vals_val_get(section, 'FLATTENING_FRACTION', r_val=fraction, explicit=explicit_scale)
      IF (explicit_scale .AND. .NOT. flatten) THEN
         CPABORT('FLATTENING_FRACTION requires SPECTRAL_FLATTENING.')
      END IF
      IF (.NOT. ieee_is_finite(fraction) .OR. fraction < 0.0_dp .OR. fraction > 1.0_dp) THEN
         CPABORT('FLATTENING_FRACTION must lie in [0,1].')
      END IF
      CALL section_vals_val_get(section, 'FLATTENING_SCALE', r_val=flatten_scale)
      CALL section_vals_val_get(section, 'EPS_FLATTENING', r_val=eps_flattening)
      CALL section_vals_val_get(section, 'EPS_ELECTRONIC_GAP', r_val=eps_electronic_gap)
      IF (periodic_metric .AND. (.NOT. ieee_is_finite(eps_electronic_gap) .OR. eps_electronic_gap < 0.0_dp)) THEN
         CPABORT('PERIODIC_METRIC requires nonnegative finite EPS_ELECTRONIC_GAP.')
      END IF
      IF (flatten) THEN
         IF (.NOT. ALL(ieee_is_finite([flatten_scale, eps_flattening, eps_electronic_gap]))) THEN
            CPABORT('SPECTRAL_FLATTENING requires finite scales and tolerances.')
         END IF
         IF (flatten_scale <= 0.0_dp .OR. eps_flattening <= 0.0_dp .OR. eps_flattening >= 1.0_dp .OR. &
             eps_electronic_gap < 0.0_dp) THEN
            CPABORT('SPECTRAL_FLATTENING: invalid scale or tolerance.')
         END IF
      END IF
      CALL section_vals_val_get(section, 'POSITION', n_rep_val=nposition)
      n = nao
      IF (do_soc) n = 2*nao
      IF (modes < 0 .OR. modes > n) CPABORT('Invalid LEADING_MODES.')
      IF (cubes .AND. para_env%is_source()) THEN
         ALLOCATE (fields(n, n, 1 + COUNT([.NOT. periodic_localizer, modes > 0]) + &
                          MERGE(3, 0, tensor .AND. .NOT. periodic_localizer)))
      END IF
      IF (torus) THEN
         NULLIFY (matrix_ks, matrix_s)
         CALL localizer_torus_operators(qs_env, grid, directions(:ndim), do_soc, matrix_ks, matrix_s, &
                                        cosines, positions, soc_matrices)
      ELSE IF (do_soc) THEN
         IF (.NOT. ASSOCIATED(soc_matrices)) CALL finite_ao_soc(qs_env, soc_matrices)
      END IF
      IF (output_unit > 0) THEN
         IF (periodic_localizer) THEN
            WRITE (output_unit, '(/,T2,A)') 'SPECTRAL_LOCALIZER| Periodic Born-von-Karman DBCSR localizer'
            WRITE (output_unit, '(T2,A,3I6)') 'SPECTRAL_LOCALIZER| Full analysis mesh: ', grid
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Analytic cos(G.r)/sin(G.r); no finite-coordinate substitution.'
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Finite AO torus diagnostic; converge basis, supercell and ETA.'
         ELSE
            WRITE (output_unit, '(/,T2,A)') 'SPECTRAL_LOCALIZER| Finite-system DBCSR localizer'
         END IF
         IF (solver == 0) THEN
            IF (ndim == 3) THEN
               WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| LAPACK real LU/QR sign; independent generalized chiral gap.'
            ELSE
               WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| LAPACK LDL inertia with eigenvalue validation.'
            END IF
         ELSE
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Native DBCSR LDL inertia and generalized gap brackets.'
            IF (aii) THEN
               WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Native DBCSR sparse Pfaffian.'
            END IF
         END IF
         WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Localizer dimension: ', MERGE(4*n, 2*n, ndim == 3)
         IF (ndim == 3) THEN
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Three-dimensional AII; chiral determinant sign.'
         ELSE
            WRITE (output_unit, '(T2,A,2A)') 'SPECTRAL_LOCALIZER| Oriented plane: ', axes(directions(:2))
         END IF
         IF (.NOT. periodic_localizer) THEN
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Check basis, volume and KAPPA convergence.'
         END IF
         IF (.NOT. do_soc) WRITE (output_unit, '(T2,A)') &
            'SPECTRAL_LOCALIZER| Real scalar Hamiltonian: no nonzero class A Chern index is expected.'
      END IF
      IF (periodic_metric) THEN
         NULLIFY (twists)
         ALLOCATE (weights(4, MERGE(4, 1, tensor)))
         CALL torus_metric_twists(qs_env, grid, directions(:2), twists, weights)
         ALLOCATE (operators(SIZE(twists) + 1))
         IF (do_soc) THEN
            CALL localizer_ao_operators(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, twists, &
                                        operators, metric, soc_matrices)
         ELSE
            CALL localizer_ao_operators(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, twists, operators, metric)
         END IF
         CALL dbcsr_deallocate_matrix_set(twists)
         CALL projector_spread(qs_env, operators, metric, weights, energies, eps_electronic_gap, grid, &
                               nao, do_soc, cubes, cube_section, output_unit)
         DO axis = 1, SIZE(operators)
            CALL localizer_dbcsr_release(operators(axis))
         END DO
         DEALLOCATE (operators)
         CALL localizer_dbcsr_release(metric)
      END IF
      IF (flatten) THEN
         ALLOCATE (flat_hamiltonian)
         IF (do_soc) THEN
            CALL localizer_ao_operators(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, positions(:0), &
                                        physical_h, physical_metric, soc_matrices)
         ELSE
            CALL localizer_ao_operators(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, positions(:0), &
                                        physical_h, physical_metric)
         END IF
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Flattening scale [hartree]: ', flatten_scale
            WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Flattening fraction: ', fraction
            WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Gaps and indices refer to the interpolated Hamiltonian.'
            IF (periodic_localizer) THEN
               WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Flattening in complete primitive Bloch blocks.'
               WRITE (output_unit, '(T2,A)') &
                  'SPECTRAL_LOCALIZER| Residuals: translation, metric orthonormality, eigenproblem, Hermiticity.'
            END IF
         END IF
      END IF
      DO ie = 1, SIZE(energies)
         build_energy = energies(ie)
         IF (flatten) THEN
            CALL timeset('localizer_spectral_flattening', solver_handle)
            IF (periodic_localizer) THEN
               CALL localizer_flatten_bloch(physical_h(1), physical_metric, grid, MERGE(2, 1, do_soc), &
                                            energies(ie), flatten_scale, eps_flattening, eps_metric, eps_electronic_gap, &
                                            para_env, flat_hamiltonian, electronic_gap(1), physical_ratio, &
                                            flatten_residuals, status)
               electronic_gap(2) = electronic_gap(1)
            ELSE
               CALL localizer_flatten_checked(physical_h(1), physical_metric, energies(ie), flatten_scale, eps_flattening, &
                                              eps_metric, eps_electronic_gap, solver /= 0, para_env, flat_hamiltonian, &
                                              electronic_gap, physical_ratio, flatten_residuals, status)
            END IF
            CALL timestop(solver_handle)
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Flattening query [hartree]: ', energies(ie)
               WRITE (output_unit, '(T2,A,2ES23.14)') &
                  'SPECTRAL_LOCALIZER| Original electronic gap bracket [hartree]: ', electronic_gap
               WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Original metric ratio bound: ', physical_ratio
               WRITE (output_unit, '(T2,A,4ES14.5)') 'SPECTRAL_LOCALIZER| Flattening residuals: ', flatten_residuals
            END IF
            SELECT CASE (status)
            CASE (0)
            CASE (1)
               CPABORT('SPECTRAL_FLATTENING: electronic gap unresolved; no index.')
            CASE (-2)
               CPABORT('SPECTRAL_FLATTENING: invalid original AO metric.')
            CASE (-6)
               CPABORT('SPECTRAL_FLATTENING: sign iteration or structure failed.')
            CASE (-7)
               CPABORT('SPECTRAL_FLATTENING: broken torus translations.')
            CASE DEFAULT
               CPABORT('SPECTRAL_FLATTENING: input or gap factorization failed.')
            END SELECT
            IF (fraction < 1.0_dp) THEN
               ! The flattened operator is already shifted. Only the dispersive part needs -E S.
               CALL dbcsr_add(flat_hamiltonian%real_part, physical_h(1)%real_part, fraction, 1.0_dp - fraction)
               CALL dbcsr_add(flat_hamiltonian%imaginary_part, physical_h(1)%imaginary_part, fraction, 1.0_dp - fraction)
               CALL dbcsr_add(flat_hamiltonian%real_part, physical_metric%real_part, 1.0_dp, -(1.0_dp - fraction)*energies(ie))
            END IF
            build_energy = 0.0_dp
         END IF
         DO ip = 1, nposition
            CALL section_vals_val_get(section, 'POSITION', i_rep_val=ip, r_vals=point)
            IF (.NOT. ALL(ieee_is_finite(point))) THEN
               CPABORT('SPECTRAL_LOCALIZER requires finite POSITION.')
            END IF
            local_point(:ndim) = point(directions(:ndim))
            IF (periodic_localizer) THEN
               DO axis = 1, ndim
                  local_point(axis) = twopi*DOT_PRODUCT(cell%h_inv(directions(axis), :), point)/ &
                                      REAL(grid(directions(axis)), dp)
               END DO
            END IF
            DO ik = 1, SIZE(kappas)
               IF (ndim == 3) THEN
                  CALL localizer_dbcsr_3d_build(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, positions, &
                                                local_point, build_energy, kappas(ik), localizer, metric, soc_matrices, &
                                                shifted_hamiltonian=flat_hamiltonian, periodic_cosines=cosines)
               ELSE IF (do_soc) THEN
                  CALL localizer_dbcsr_build(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, &
                                             positions(directions(1))%matrix, positions(directions(2))%matrix, &
                                             local_point(:2), build_energy, kappas(ik), localizer, metric, soc_matrices, cosines, &
                                             shifted_hamiltonian=flat_hamiltonian)
               ELSE
                  CALL localizer_dbcsr_build(matrix_ks(spin_channel)%matrix, matrix_s(1)%matrix, &
                                             positions(directions(1))%matrix, positions(directions(2))%matrix, &
                                             local_point(:2), build_energy, kappas(ik), localizer, metric, &
                                             periodic_cosines=cosines, shifted_hamiltonian=flat_hamiltonian)
               END IF
               IF (solver == 0) THEN
                  CALL localizer_dbcsr_dense(localizer, para_env, local_dense)
                  CALL localizer_dbcsr_dense(metric, para_env, metric_dense)
                  IF (para_env%is_source()) THEN
                     IF (ndim == 3) THEN
                        CALL localizer_3d_matrix_evaluate(local_dense, metric_dense(:n, :n), &
                                                          matrix_tolerance, eps_metric, eps_gap, invariant, gap, &
                                                          metric_ratio, status)
                     ELSE
                        CALL localizer_matrix_evaluate(local_dense, metric_dense(:n, :n), aii, &
                                                       matrix_tolerance, eps_metric, eps_gap, invariant, gap, metric_ratio, status)
                     END IF
                     IF (geometry .AND. (status == 0 .OR. status == 1)) THEN
                        CALL localizer_geometry(local_dense, metric_dense(:n, :n), geometry_sigma, &
                                                geometry_weight, geometry_status, fields, kappas(ik), eps_electronic_gap, modes, &
                                                periodic_localizer, tensor .AND. .NOT. periodic_localizer)
                        IF (geometry_status < 0) status = -7
                        IF (geometry_status == -5) status = -8
                        IF (geometry_status == -6) status = -9
                     END IF
                     IF (status < 0 .AND. output_unit > 0 .AND. ndim == 2) THEN
                        WRITE (output_unit, '(T2,A,I0,2ES14.5)') &
                           'SPECTRAL_LOCALIZER| Failure status and L/B Hermiticity residuals: ', status, &
                           MAXVAL(ABS(local_dense - CONJG(TRANSPOSE(local_dense)))), &
                           MAXVAL(ABS(metric_dense - CONJG(TRANSPOSE(metric_dense))))
                     END IF
                  END IF
                  DEALLOCATE (local_dense, metric_dense)
               ELSE
                  CALL localizer_dbcsr_check(localizer, para_env, matrix_tolerance, valid)
                  IF (.NOT. valid) THEN
                     CALL cp_abort(__LOCATION__, &
                                   'SPECTRAL_LOCALIZER: nonfinite or non-Hermitian sparse localizer.')
                  END IF
                  CALL localizer_dbcsr_check(metric, para_env, matrix_tolerance, valid)
                  IF (.NOT. valid) THEN
                     CALL cp_abort(__LOCATION__, &
                                   'SPECTRAL_LOCALIZER: nonfinite or non-Hermitian sparse metric.')
                  END IF
                  CALL localizer_dbcsr_pencil(localizer, metric, para_env, order, rows, cols, &
                                              sparse_a, sparse_b, sparse_identity)
                  CALL timeset('localizer_gap_and_metric', solver_handle)
                  CALL localizer_sparse_evaluate(order, rows, cols, sparse_a, sparse_b, sparse_identity, para_env, &
                                                 eps_metric, eps_gap, invariant, gap, gap_upper, metric_ratio, statistics, status)
                  CALL timestop(solver_handle)
                  pfaffian_residual = 0.0_dp
                  pfaffian_fill = 0
                  pfaffian_peak = 0
                  IF (aii .AND. status == 0) THEN
                     IF (invariant /= 0) THEN
                        status = -3
                     ELSE
                        CALL timeset('localizer_skew_pfaffian', solver_handle)
                        CALL sparse_z2_evaluate(order, rows, cols, sparse_a, sparse_b, para_env, &
                                                matrix_tolerance, metric_ratio, gap, invariant, &
                                                pfaffian_residual, pfaffian_fill, status, &
                                                max_memory_bytes=INT(pfaffian_memory, int_8)*1024_int_8**2, &
                                                peak_memory_bytes=pfaffian_peak)
                        CALL timestop(solver_handle)
                     END IF
                  END IF
                  DEALLOCATE (rows, cols, sparse_a, sparse_b, sparse_identity)
               END IF
               CALL localizer_dbcsr_release(localizer)
               CALL localizer_dbcsr_release(metric)
               CALL para_env%bcast(status, para_env%source)
               IF (status < 0 .OR. status > 1) THEN
                  IF (solver /= 0 .AND. output_unit > 0) THEN
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Sparse solver status: ', status
                  END IF
                  SELECT CASE (status)
                  CASE (-2)
                     CALL cp_abort(__LOCATION__, &
                                   'SPECTRAL_LOCALIZER: invalid AO metric; check basis/EPS_METRIC.')
                  CASE (-3)
                     CPABORT('SPECTRAL_LOCALIZER: broken physical TR/AII structure.')
                  CASE (-9)
                     CPABORT('LEADING_MODES splits a multiplet or selects null modes.')
                  CASE (-8)
                     CPABORT('GEOMETRY_CUBES: unresolved spectral projector.')
                  CASE (-7)
                     CALL cp_abort(__LOCATION__, &
                                   'QUANTUM_GEOMETRY: block normalization or singular value calculation failed.')
                  CASE (-6)
                     CPABORT('Pfaffian memory exhausted: check PFAFFIAN_MEMORY.')
                  CASE DEFAULT
                     CPABORT('Localizer data invalid or factorization failed.')
                  END SELECT
               END IF
               IF (geometry) THEN
                  CALL para_env%bcast(geometry_status, para_env%source)
                  IF (geometry_status == 0) THEN
                     CALL para_env%bcast(geometry_sigma, para_env%source)
                     CALL para_env%bcast(geometry_weight, para_env%source)
                     IF (cubes) THEN
                        CALL geometry_cubes(qs_env, cube_section, fields, nao, do_soc, ie, ip, ik, output_unit, &
                                            periodic_localizer, grid)
                     END IF
                  END IF
               END IF
               CALL para_env%bcast(invariant, para_env%source)
               CALL para_env%bcast(gap, para_env%source)
               CALL para_env%bcast(metric_ratio, para_env%source)
               IF (output_unit > 0) THEN
                  WRITE (output_unit, '(T2,A,3ES23.14)') 'SPECTRAL_LOCALIZER| Position [bohr]: ', point
                  WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Energy [hartree]: ', energies(ie)
                  IF (periodic_localizer) THEN
                     WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Eta [hartree]: ', kappas(ik)
                  ELSE
                     WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Kappa [hartree/bohr]: ', kappas(ik)
                  END IF
                  IF (solver == 0) THEN
                     IF (geometry) THEN
                        IF (geometry_status == 0) THEN
                           WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Geometry sigma_max: ', geometry_sigma
                           WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Geometry trace K^H K: ', geometry_weight
                        ELSE
                           WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| Geometry undefined: rank-deficient block column.'
                        END IF
                     END IF
                     WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Metric ratio: ', metric_ratio
                  ELSE
                     WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Metric ratio lower bound: ', metric_ratio
                     WRITE (output_unit, '(T2,A,2ES23.14)') 'SPECTRAL_LOCALIZER| Gap bracket [hartree]: ', gap, gap_upper
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Sparse factorizations: ', statistics%factorizations
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Sparse input entries: ', statistics%input_entries
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Factor entries: ', statistics%factor_entries
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Factor real workspace entries: ', &
                        statistics%factor_workspace_entries
                     WRITE (output_unit, '(T2,A,F14.3)') &
                        'SPECTRAL_LOCALIZER| LDL real buffers estimate [MiB/rank]: ', statistics%peak_memory_mb
                     IF (aii) THEN
                        WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Pfaffian solve residual: ', pfaffian_residual
                        WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Pfaffian scalar panel entries: ', pfaffian_fill
                        WRITE (output_unit, '(T2,A,F14.3)') 'SPECTRAL_LOCALIZER| Pfaffian numerical buffers [MiB]: ', &
                           REAL(pfaffian_peak, dp)/1024.0_dp**2
                     END IF
                  END IF
                  WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Gap [hartree]: ', gap
                  IF (status == 1) THEN
                     WRITE (output_unit, '(T2,A)') 'SPECTRAL_LOCALIZER| UNRESOLVED: gap or factorization below accuracy; no index.'
                  ELSE IF (aii) THEN
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Z2 index: ', invariant
                  ELSE
                     WRITE (output_unit, '(T2,A,I0)') 'SPECTRAL_LOCALIZER| Chern index: ', invariant
                  END IF
               END IF
            END DO
         END DO
         IF (flatten) CALL localizer_dbcsr_release(flat_hamiltonian)
      END DO
      IF (flatten) THEN
         CALL localizer_dbcsr_release(physical_h(1))
         CALL localizer_dbcsr_release(physical_metric)
         DEALLOCATE (flat_hamiltonian)
      END IF
      CALL dbcsr_deallocate_matrix_set(positions)
      IF (ASSOCIATED(cosines)) CALL dbcsr_deallocate_matrix_set(cosines)
      IF (ASSOCIATED(soc_matrices)) CALL dbcsr_deallocate_matrix_set(soc_matrices)
      IF (torus) THEN
         CALL dbcsr_deallocate_matrix_set(matrix_ks)
         CALL dbcsr_deallocate_matrix_set(matrix_s)
      END IF
      CALL timestop(handle)
   END SUBROUTINE qs_scf_post_localizer

! **************************************************************************************************
!> \brief Occupied finite-step metric in the physical, unflattened generalized eigensystem.
!> \param qs_env Quickstep environment
!> \param operators Hamiltonian followed by cosine and sine pairs
!> \param metric Spin-extended AO overlap
!> \param weights In-plane link weights
!> \param energies Projector cuts
!> \param tol Minimum resolved distance to a level
!> \param grid Torus replication
!> \param nao Scalar basis dimension
!> \param soc Spinor calculation
!> \param cubes Collocate the occupied kernel
!> \param section Cube print key
!> \param output_unit Localizer output
! **************************************************************************************************
   SUBROUTINE projector_spread(qs_env, operators, metric, weights, energies, tol, grid, nao, soc, cubes, section, output_unit)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(localizer_matrix_type), INTENT(INOUT)         :: operators(:), metric
      REAL(dp), INTENT(IN)                               :: weights(:, :), energies(:), tol
      INTEGER, INTENT(IN)                                :: grid(3), nao
      LOGICAL, INTENT(IN)                                :: soc, cubes
      TYPE(section_vals_type), POINTER                   :: section
      INTEGER, INTENT(IN)                                :: output_unit

      COMPLEX(dp), PARAMETER                             :: one = (1.0_dp, 0.0_dp), &
                                                            zero = (0.0_dp, 0.0_dp)

      COMPLEX(dp), ALLOCATABLE                           :: a(:, :), c(:, :), d(:, :, :), &
                                                            link(:, :), overlap(:, :), tmp(:, :)
      INTEGER                                            :: f, ie, j, k, n, nf, occ, status
      REAL(dp)                                           :: trace
      REAL(dp), ALLOCATABLE                              :: fields(:, :, :), levels(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL get_qs_env(qs_env, para_env=para_env)
      CALL localizer_dbcsr_dense(operators(1), para_env, a)
      CALL localizer_dbcsr_dense(metric, para_env, overlap)
      nf = SIZE(weights, 2)
      n = SIZE(a, 1)
      IF (para_env%is_source()) THEN
         ALLOCATE (c(n, n), levels(n))
         CALL projected_eigensystem(a, overlap, levels, c, status)
         IF (status /= 0) CPABORT('PERIODIC_METRIC: generalized eigensystem failed.')
         IF (cubes) ALLOCATE (fields(n, n, nf))
      END IF
      DEALLOCATE (a, overlap)
      DO ie = 1, SIZE(energies)
         IF (para_env%is_source()) THEN
            occ = COUNT(levels < energies(ie))
            IF (occ == 0 .OR. occ == n .OR. MINVAL(ABS(levels - energies(ie))) <= tol) THEN
               CPABORT('PERIODIC_METRIC requires ENERGY in a resolved internal gap.')
            END IF
            ALLOCATE (d(occ, occ, nf), link(occ, occ), tmp(n, occ))
            d = zero
            DO k = 1, occ
               d(k, k, :) = SUM(weights, DIM=1)
            END DO
         END IF
         ! With M = X+iY in the occupied space, (M M^H + M^H M)/2 = X^2 + Y^2.
         ! Keep the identity term exact, including leakage outside the finite AO span.
         DO j = 2, SIZE(operators)
            CALL localizer_dbcsr_dense(operators(j), para_env, a)
            IF (para_env%is_source()) THEN
               CALL zgemm('N', 'N', n, occ, n, one, a, n, c, n, zero, tmp, n)
               CALL zgemm('C', 'N', occ, occ, n, one, c, n, tmp, n, zero, link, occ)
               CALL zgemm('N', 'C', occ, occ, occ, one, link, occ, link, occ, zero, tmp, n)
               DO f = 1, nf
                  d(:, :, f) = d(:, :, f) - weights(j/2, f)*tmp(:occ, :)
               END DO
            END IF
            DEALLOCATE (a)
         END DO
         IF (para_env%is_source()) THEN
            trace = SUM([(REAL(d(k, k, 1), dp), k=1, occ)])
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T2,A,I0,A,I0)') 'SPECTRAL_LOCALIZER| Metric at ENERGY ', ie, ', occupied states: ', occ
               WRITE (output_unit, '(T2,A,ES23.14)') 'SPECTRAL_LOCALIZER| Periodic metric per cell [bohr^2]: ', trace/PRODUCT(grid)
            END IF
            IF (cubes) THEN
               ALLOCATE (a(n, n))
               DO f = 1, nf
                  CALL zgemm('N', 'N', n, occ, occ, one, c, n, d(:, :, f), occ, zero, tmp, n)
                  CALL zgemm('N', 'C', n, n, occ, one, tmp, n, c, n, zero, a, n)
                  fields(:, :, f) = REAL(a, dp)
               END DO
               DEALLOCATE (a)
            END IF
            DEALLOCATE (d, link, tmp)
         END IF
         IF (cubes) CALL geometry_cubes(qs_env, section, fields, nao, soc, ie, 0, 0, output_unit, .TRUE., grid, metric_only=.TRUE.)
      END DO
   END SUBROUTINE projector_spread

! **************************************************************************************************
!> \brief Collocate spin-traced AO kernels on the GPW grid, without touching the SCF density.
!> \param qs_env Quickstep environment
!> \param section Cube print key
!> \param fields Real parts of physical kernels, allocated only on the source
!> \param nao Scalar basis dimension
!> \param soc Whether to sum two diagonal spin blocks
!> \param ie Energy index
!> \param ip Position index
!> \param ik Scale index
!> \param output_unit Localizer output
!> \param periodic Use the periodized Gaussian basis on the full torus
!> \param replicas Torus dimensions in primitive cells
!> \param metric_only Write only the periodic occupied spread, once per energy
! **************************************************************************************************
   SUBROUTINE geometry_cubes(qs_env, section, fields, nao, soc, ie, ip, ik, output_unit, periodic, replicas, metric_only)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: section
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: fields(:, :, :)
      INTEGER, INTENT(IN)                                :: nao
      LOGICAL, INTENT(IN)                                :: soc
      INTEGER, INTENT(IN)                                :: ie, ip, ik, output_unit
      LOGICAL, INTENT(IN)                                :: periodic
      INTEGER, INTENT(IN)                                :: replicas(3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: metric_only

      CHARACTER(LEN=12), PARAMETER :: labels(6) = [CHARACTER(LEN=12)::'QG-MARKER', 'QG-METRIC', &
         'QG-MODES', 'QG-G11', 'QG-G22', 'QG-G12']
      CHARACTER(LEN=64), PARAMETER :: titles(6) = [CHARACTER(LEN=64):: &
         'SPECTRAL LOCALIZER MARKER [bohr^-3]', 'SYMMETRIZED QUANTUM METRIC [bohr^-1]', &
         'LEADING MODE PROJECTOR [bohr^-3]', 'IN-PLANE METRIC 11 [bohr^-1]', &
         'IN-PLANE METRIC 22 [bohr^-1]', 'IN-PLANE METRIC 12 [bohr^-1]']

      CHARACTER(LEN=64)                                  :: name
      INTEGER                                            :: col, f, i, label, nf, order(6), row, &
                                                            unit_nr
      LOGICAL                                            :: spread, tensor, transposed
      REAL(dp)                                           :: charge
      REAL(dp), ALLOCATABLE                              :: ao(:, :), zeff(:)
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_iterator_type)                          :: it
      TYPE(dbcsr_p_type), POINTER                        :: rho_ao(:)
      TYPE(dbcsr_type), POINTER                          :: matrix
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(pw_c1d_gs_type)                               :: fourier
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: grid
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_subsys_type), POINTER                      :: subsys

      logger => cp_get_default_logger()
      CALL get_qs_env(qs_env, rho=rho, ks_env=ks_env, pw_env=pw_env, subsys=subsys, qs_kind_set=kinds, para_env=para_env)
      CALL qs_subsys_get(subsys, particles=particles)
      ALLOCATE (ao(nao, nao), zeff(particles%n_els))
      DO i = 1, particles%n_els
         CALL get_qs_kind(kinds(particles%els(i)%atomic_kind%kind_number), zeff=zeff(i))
      END DO
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      IF (.NOT. periodic) THEN
         CALL qs_rho_get(rho, rho_ao=rho_ao)
         CALL pool%create_pw(grid)
         CALL pool%create_pw(fourier)
         ALLOCATE (matrix)
         CALL dbcsr_copy(matrix, rho_ao(1)%matrix)
      END IF
      CALL section_vals_val_get(section, 'LEADING_MODES', i_val=i)
      CALL section_vals_val_get(section, 'METRIC_TENSOR', l_val=tensor)
      spread = .FALSE.
      IF (PRESENT(metric_only)) spread = metric_only
      ! The periodic projector is collocated separately, once per energy.
      nf = 0
      IF (.NOT. spread) THEN
         nf = 1
         order(1) = 1
      END IF
      IF (spread .OR. .NOT. periodic) THEN
         nf = nf + 1
         order(nf) = 2
         IF (tensor) THEN
            order(nf + 1:nf + 3) = [4, 5, 6]
            nf = nf + 3
         END IF
      END IF
      IF (.NOT. spread .AND. i > 0) THEN
         nf = nf + 1
         order(nf) = 3
      END IF
      IF (para_env%is_source()) THEN
         CPASSERT(SIZE(fields, 3) == nf)
      END IF
      DO f = 1, nf
         IF (para_env%is_source()) THEN
            ao(:, :) = fields(:nao, :nao, f)
            IF (soc) ao(:, :) = ao + fields(nao + 1:, nao + 1:, f)
         END IF
         CALL para_env%bcast(ao, para_env%source)
         label = order(f)
         IF (spread) THEN
            WRITE (name, '(A,"-",I0)') TRIM(labels(label)), ie
         ELSE
            WRITE (name, '(A,3("-",I0))') TRIM(labels(label)), ie, ip, ik
         END IF
         IF (periodic) THEN
            unit_nr = cp_print_key_unit_nr(logger, section, "", extension=".cube", middle_name=TRIM(name), &
                                           file_position="REWIND", log_filename=.FALSE.)
            CALL torus_cube(qs_env, particles, kinds, zeff, ao, replicas, pool%pw_grid%npts, &
                            section_get_ivals(section, "STRIDE"), unit_nr, titles(label), charge)
            CALL cp_print_key_finished_output(unit_nr, logger, section, "")
            IF (output_unit > 0) WRITE (output_unit, '(T2,3A,ES23.14)') &
               'SPECTRAL_LOCALIZER| ', TRIM(labels(label)), ' grid integral: ', charge
            CYCLE
         END IF
         CALL dbcsr_iterator_start(it, matrix)
         DO WHILE (dbcsr_iterator_blocks_left(it))
            CALL dbcsr_iterator_next_block(it, block=block, row_offset=row, col_offset=col, transposed=transposed)
            IF (transposed) THEN
               block = ao(col:col + SIZE(block, 1) - 1, row:row + SIZE(block, 2) - 1)
            ELSE
               block = ao(row:row + SIZE(block, 1) - 1, col:col + SIZE(block, 2) - 1)
            END IF
         END DO
         CALL dbcsr_iterator_stop(it)
         CALL calculate_rho_elec(matrix_p=matrix, rho=grid, rho_gspace=fourier, total_rho=charge, ks_env=ks_env)
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T2,3A,ES23.14)') 'SPECTRAL_LOCALIZER| ', TRIM(labels(label)), ' grid integral: ', -charge
         END IF
         unit_nr = cp_print_key_unit_nr(logger, section, "", extension=".cube", middle_name=TRIM(name), &
                                        file_position="REWIND", log_filename=.FALSE.)
         CALL cp_pw_to_cube(grid, unit_nr, TRIM(titles(label)), particles=particles, zeff=zeff, &
                            stride=section_get_ivals(section, "STRIDE"))
         CALL cp_print_key_finished_output(unit_nr, logger, section, "")
      END DO
      IF (.NOT. periodic) THEN
         CALL dbcsr_release(matrix)
         DEALLOCATE (matrix)
         CALL pool%give_back_pw(fourier)
         CALL pool%give_back_pw(grid)
      END IF
   END SUBROUTINE geometry_cubes

! **************************************************************************************************
!> \brief Collocate a spin-traced AO kernel on the full property torus, one plane at a time.
!> \param qs_env Quickstep environment
!> \param particles Primitive cell particles
!> \param kinds Orbital basis sets
!> \param zeff Effective charges
!> \param ao Real symmetric density kernel in cell-major order
!> \param replicas Property mesh
!> \param npts Primitive auxiliary grid dimensions
!> \param stride Requested sampling stride
!> \param unit_nr Cube file on the source
!> \param title Cube description
!> \param integral Quadrature on the exported grid
! **************************************************************************************************
   SUBROUTINE torus_cube(qs_env, particles, kinds, zeff, ao, replicas, npts, stride, unit_nr, title, integral)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      REAL(dp), INTENT(IN)                               :: zeff(:), ao(:, :)
      INTEGER, INTENT(IN)                                :: replicas(3), npts(3), stride(3), &
                                                            unit_nr
      CHARACTER(LEN=*), INTENT(IN)                       :: title
      REAL(dp), INTENT(OUT)                              :: integral

      INTEGER                                            :: atom, axis, block_size, dims(3), i, &
                                                            ix, iy, iz, last, na, nao, &
                                                            per_cell(3), z
      INTEGER, ALLOCATABLE                               :: first(:)
      REAL(dp)                                           :: delta(3, 3), shift(3), xyz(3)
      REAL(dp), ALLOCATABLE                              :: centers(:, :), plane(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL get_qs_env(qs_env, cell=cell, ks_env=ks_env, para_env=para_env)
      CALL get_ks_env(ks_env, kpoints=kpoints)
      na = particles%n_els
      ALLOCATE (first(na), centers(3, na))
      nao = 0
      DO atom = 1, na
         CALL get_qs_kind(kinds(particles%els(atom)%atomic_kind%kind_number), basis_set=basis)
         first(atom) = nao + 1
         nao = nao + basis%nsgf
         ! Use the same representative as the ordered Berry integrals.
         xyz = particles%els(atom)%r
         IF (kpoints%nkp > 0 .AND. kpoints%symmetry) THEN
            centers(:, atom) = pbc_stable(xyz, cell)
         ELSE
            centers(:, atom) = pbc(xyz, cell)
         END IF
      END DO
      CPASSERT(nao*PRODUCT(replicas) == SIZE(ao, 1))
      per_cell = 1 + (npts - 1)/stride
      dims = per_cell*replicas
      DO axis = 1, 3
         delta(:, axis) = cell%hmat(:, axis)/REAL(per_cell(axis), dp)
      END DO
      IF (para_env%is_source()) THEN
         WRITE (unit_nr, '(A)') TRIM(title), 'CP2K periodic localizer, X outermost, Z innermost'
         WRITE (unit_nr, '(I8,3F18.10)') na*PRODUCT(replicas), 0.0_dp, 0.0_dp, 0.0_dp
         DO axis = 1, 3
            WRITE (unit_nr, '(I8,3F18.10)') dims(axis), delta(:, axis)
         END DO
         DO i = 1, PRODUCT(replicas)
            shift = MATMUL(cell%hmat, REAL(cell_coordinates(i, replicas), dp))
            DO atom = 1, na
               CALL get_atomic_kind(particles%els(atom)%atomic_kind, z=z)
               xyz = MATMUL(cell%h_inv, centers(:, atom) + shift)
               WHERE (cell%perd /= 0) xyz = MODULO(xyz, REAL(replicas, dp))
               WRITE (unit_nr, '(I8,4F18.10)') z, zeff(atom), MATMUL(cell%hmat, xyz)
            END DO
         END DO
      END IF

      ALLOCATE (plane(dims(3), dims(2)))
      integral = 0.0_dp
      ! Keep each batch short along z, which can itself be a replicated axis.
      block_size = MIN(128, per_cell(3))
      DO ix = 0, dims(1) - 1
         plane = 0.0_dp
         DO iy = para_env%mepos, dims(2) - 1, para_env%num_pe
            DO iz = 0, dims(3) - 1, block_size
               last = MIN(iz + block_size, dims(3))
               CALL collocate(ix, iy, iz, plane(iz + 1:last, iy + 1))
            END DO
         END DO
         CALL para_env%sum(plane)
         integral = integral + SUM(plane)
         IF (para_env%is_source()) THEN
            DO iy = 1, dims(2)
               WRITE (unit_nr, '(6(1X,ES16.8))') plane(:, iy)
            END DO
         END IF
      END DO
      integral = integral*ABS(cell%deth)/PRODUCT(REAL(per_cell, dp))

   CONTAINS

! **************************************************************************************************
!> \brief Sum periodic images with the same residue before contracting the kernel.
!> \param x First x index
!> \param y First y index
!> \param z0 First z index
!> \param density Values on a contiguous line segment
! **************************************************************************************************
      SUBROUTINE collocate(x, y, z0, density)
         INTEGER, INTENT(IN)                                :: x, y, z0
         REAL(dp), INTENT(OUT)                              :: density(:)

         INTEGER                                            :: a, col, hi(3), j, lo(3), nc, np, &
                                                               r(3), rep(3), rx, ry, rz
         INTEGER, ALLOCATABLE                               :: active(:)
         REAL(dp)                                           :: extent(3), origin(3), radius, width(3)
         REAL(dp), ALLOCATABLE                              :: disp(:, :), phi(:, :), points(:, :), &
                                                               product_ao(:, :), sub(:, :), &
                                                               vals(:, :)
         TYPE(gto_basis_set_type), POINTER                  :: gto

         np = SIZE(density)
         ALLOCATE (points(3, np), disp(3, np), phi(np, SIZE(ao, 1)))
         DO j = 1, np
            points(:, j) = MATMUL(delta, REAL([x, y, z0 + j - 1], dp))
         END DO
         width = [0.0_dp, 0.0_dp, REAL(np - 1, dp)/per_cell(3)]
         phi = 0.0_dp
         DO a = 1, na
            CALL get_qs_kind(kinds(particles%els(a)%atomic_kind%kind_number), basis_set=gto)
            radius = MAXVAL(gto%set_radius)
            origin = MATMUL(cell%h_inv, points(:, 1) - centers(:, a))
            extent = radius*SQRT(SUM(cell%h_inv**2, DIM=2))
            lo = CEILING(origin - extent)*cell%perd
            hi = FLOOR(origin + width + extent)*cell%perd
            ALLOCATE (vals(np, gto%nsgf))
            DO rz = lo(3), hi(3)
               DO ry = lo(2), hi(2)
                  DO rx = lo(1), hi(1)
                     r = [rx, ry, rz]
                     disp(:, :) = points - SPREAD(centers(:, a) + MATMUL(cell%hmat, REAL(r, dp)), 2, np)
                     IF (MINVAL(SUM(disp**2, DIM=1)) > radius**2) CYCLE
                     CALL gaussian_basis_fields_evaluate(gto, disp, vals, cutoff_squared=radius**2)
                     rep = MODULO(r, replicas)
                     col = first(a) + nao*(rep(1) + replicas(1)*(rep(2) + replicas(2)*rep(3)))
                     phi(:, col:col + gto%nsgf - 1) = phi(:, col:col + gto%nsgf - 1) + vals
                  END DO
               END DO
            END DO
            DEALLOCATE (vals)
         END DO
         nc = COUNT(ANY(phi /= 0.0_dp, DIM=1))
         ALLOCATE (active(nc))
         active(:) = PACK([(j, j=1, SIZE(ao, 1))], ANY(phi /= 0.0_dp, DIM=1))
         density = 0.0_dp
         IF (nc == 0) RETURN
         ALLOCATE (sub(nc, nc), product_ao(np, nc))
         sub(:, :) = ao(active, active)
         DO j = 1, nc
            IF (j /= active(j)) phi(:, j) = phi(:, active(j))
         END DO
         CALL dgemm('N', 'N', np, nc, nc, 1.0_dp, phi, np, sub, nc, 0.0_dp, product_ao, np)
         density = SUM(phi(:, :nc)*product_ao, DIM=2)
      END SUBROUTINE collocate
   END SUBROUTINE torus_cube

! **************************************************************************************************
!> \brief Analytic torus coordinates in the reciprocal frame of a Gamma supercell.
!> \param qs_env Quickstep environment
!> \param directions Two or three periodic lattice directions
!> \param cosines Newly allocated cosine matrices, indexed by oriented direction
!> \param sines Newly allocated sine matrices, indexed by lattice direction
! **************************************************************************************************
   SUBROUTINE periodic_ao_moments(qs_env, directions, cosines, sines)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: directions(:)
      TYPE(dbcsr_p_type), POINTER                        :: cosines(:), sines(:)

      INTEGER                                            :: j
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: matrix_s(:)
      TYPE(neighbor_list_set_p_type), POINTER            :: sab_orb(:)

      CALL get_qs_env(qs_env, cell=cell, matrix_s=matrix_s, sab_orb=sab_orb)
      ALLOCATE (cosines(SIZE(directions)), sines(3))
      DO j = 1, 3
         ALLOCATE (sines(j)%matrix)
         CALL dbcsr_create(sines(j)%matrix, template=matrix_s(1)%matrix, name='TORUS SIN')
         CALL cp_dbcsr_alloc_block_from_nbl(sines(j)%matrix, sab_orb)
         CALL dbcsr_set(sines(j)%matrix, 0.0_dp)
      END DO
      DO j = 1, SIZE(directions)
         ALLOCATE (cosines(j)%matrix)
         CALL dbcsr_create(cosines(j)%matrix, template=matrix_s(1)%matrix, name='TORUS COS')
         CALL cp_dbcsr_alloc_block_from_nbl(cosines(j)%matrix, sab_orb)
         CALL dbcsr_set(cosines(j)%matrix, 0.0_dp)
         CALL build_berry_moment_matrix(qs_env, cosines(j)%matrix, sines(directions(j))%matrix, &
                                        twopi*cell%h_inv(directions(j), :))
      END DO
   END SUBROUTINE periodic_ao_moments

END MODULE qs_spectral_localizer

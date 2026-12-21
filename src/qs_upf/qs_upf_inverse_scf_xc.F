!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
!> \brief Native SCF consumers of the inverse atom-centered XC residual.
MODULE qs_upf_inverse_scf_xc
   USE ao_util,                         ONLY: exp_radius
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_rotational_average
   USE mathconstants,                   ONLY: fourpi
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE paw_core_kinetic,                ONLY: paw_core_kinetic_ae_cartesian,&
                                              paw_core_kinetic_cartesian
   USE paw_dataset,                     ONLY: paw_kind_init
   USE paw_xc,                          ONLY: paw_xc_ae_core_cartesian
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_grids,                        ONLY: pw_grid_compare
   USE pw_methods,                      ONLY: pw_transfer
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_nlcc_methods,                 ONLY: get_nlcc_gaussians,&
                                              nlcc_gaussian_fields
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_block_size,&
                                              qs_upf_inverse_evaluate,&
                                              qs_upf_inverse_response
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_atom_kind_grid,&
                                              qs_upf_inverse_atom_grid_prepare,&
                                              qs_upf_inverse_atom_grid_ref_type,&
                                              qs_upf_inverse_atom_grid_response,&
                                              qs_upf_reference_rotations
   USE qs_upf_inverse_augmentation,     ONLY: qs_upf_inverse_augmentation_fourier_collocate,&
                                              qs_upf_inverse_augmentation_fourier_integrate,&
                                              qs_upf_inverse_augmentation_has_support,&
                                              qs_upf_inverse_augmentation_same_geometry
   USE qs_upf_inverse_background,       ONLY: qs_upf_inverse_background_collocate,&
                                              qs_upf_inverse_background_geometry,&
                                              qs_upf_inverse_background_integrate,&
                                              qs_upf_inverse_background_release,&
                                              qs_upf_inverse_background_scratch
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_grid_charge_type,&
                                              qs_upf_inverse_grid_collocate_dense,&
                                              qs_upf_inverse_grid_integrate_dense,&
                                              qs_upf_inverse_grid_response,&
                                              qs_upf_inverse_matrix_gather
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_density
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_background_type,&
                                              qs_upf_inverse_grid_type,&
                                              qs_upf_inverse_orbitals_type,&
                                              qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type,&
                                              qs_upf_inverse_xc_type
   USE qs_upf_inverse_xc,               ONLY: qs_upf_inverse_frame_ref_type,&
                                              qs_upf_inverse_xc_derivative_available,&
                                              qs_upf_inverse_xc_grid_evaluate,&
                                              qs_upf_inverse_xc_grid_model_response,&
                                              qs_upf_inverse_xc_grid_response,&
                                              qs_upf_inverse_xc_pw_adjoint,&
                                              qs_upf_inverse_xc_pw_fields,&
                                              qs_upf_inverse_xc_pw_geometry
   USE rs_pw_interface,                 ONLY: pw_real_transfer
   USE skala_density_constraints,       ONLY: skala_density_constraints_count,&
                                              skala_density_constraints_type,&
                                              skala_density_samples_only
   USE skala_env_types,                 ONLY: skala_gpw_state_type
   USE skala_model_selection,           ONLY: xc_section_uses_native_skala_evaluator => xc_section_uses_native_skala_grid
   USE upf_core,                        ONLY: upf_core_radial_init
   USE upf_inverse,                     ONLY: upf_inverse_kinetic_init
   USE upf_radial_fields,               ONLY: upf_radial_fields_periodic
   USE upf_types,                       ONLY: upf_nlcc_kinetic,&
                                              upf_uses_model_core_tau
   USE xc_derivatives,                  ONLY: xc_functionals_get_needs
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_scf_xc_evaluate, qs_upf_inverse_scf_xc_response
   PUBLIC :: qs_upf_inverse_scf_xc_reference
   PUBLIC :: qs_upf_inverse_scf_xc_model_response
   PUBLIC :: qs_upf_inverse_scf_xc_source_direction, qs_upf_inverse_scf_xc_source_adjoint
   PUBLIC :: qs_upf_inverse_scf_xc_source_geometry, qs_upf_inverse_xc_transfer_real

   INTEGER(KIND=int_8), PARAMETER :: max_xc_field_bytes = 64_int_8*1024*1024

CONTAINS

! **************************************************************************************************
!> \brief Prepare original kind-indexed XC reference data independently of the orbital basis.
!>        Primary and auxiliary states share the same data requirements, selected by their functional.
!> \param kinds Native kinds with original potentials and projector ordering.
!> \param kinetic Require valence kinetic kernels and the specified core kinetic-density convention.
!> \param composite_paw Use the original PAW AE valence fields for a composite learned functional.
!> \param laplacian Prepare density Laplacians for PAW on-site XC.
!> \param state Owned basis state with unallocated reference caches. Native SCF state is not installed.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_reference(kinds, kinetic, composite_paw, laplacian, state)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      LOGICAL, INTENT(IN)                                :: kinetic, composite_paw, laplacian
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state

      CHARACTER(LEN=256)                                 :: core_reason
      CHARACTER(LEN=:), ALLOCATABLE                      :: message
      INTEGER                                            :: ikind
      LOGICAL                                            :: core_available
      REAL(dp), ALLOCATABLE                              :: core_tau(:)

      CPASSERT(.NOT. ALLOCATED(state%paw))
      CPASSERT(.NOT. ALLOCATED(state%kinetic_cache))
      CPASSERT(.NOT. ALLOCATED(state%paw_reconstruction))
      ALLOCATE (state%paw(SIZE(kinds)))
      CALL init_lebedev_grids()
      DO ikind = 1, SIZE(kinds)
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
         CPASSERT(ASSOCIATED(kinds(ikind)%sgp_potential))
         CPASSERT(ALLOCATED(kinds(ikind)%sgp_potential%upf_data))
         IF (kinds(ikind)%sgp_potential%upf_data%is_paw) THEN
            CALL paw_kind_init(kinds(ikind)%sgp_potential%upf_data, &
                               kinds(ikind)%sgp_potential%upf_projectors, kinds(ikind)%ngrid_ang, &
                               state%paw(ikind), state%angular_rotations, laplacian)
         END IF
         IF (.NOT. kinetic) CYCLE
         IF (state%paw(ikind)%active) THEN
            IF (.NOT. state%paw(ikind)%xcgrid%core_kinetic%available) THEN
               message = "PAW kind "//TRIM(kinds(ikind)%name)//" requires a valid frozen-core kinetic density. "// &
                         TRIM(state%paw(ikind)%xcgrid%core_kinetic%failure_reason)//". "// &
                         "Supply compatible occupied core orbitals. For SSSP, see fetch_sssp.py --paw-core."
               CPABORT(message)
            END IF
         ELSE IF (upf_uses_model_core_tau(kinds(ikind)%sgp_potential%upf_data)) THEN
            CALL upf_nlcc_kinetic(kinds(ikind)%sgp_potential%upf_data, core_tau, core_available, core_reason)
            IF (.NOT. core_available) THEN
               message = "UPF kind "//TRIM(kinds(ikind)%name)//": "//TRIM(core_reason)
               CPABORT(message)
            END IF
         END IF
      END DO
      CALL deallocate_lebedev_grids()
      IF (composite_paw .AND. ANY(state%paw%active)) THEN
         IF (.NOT. kinetic) THEN
            CPABORT("Inverse PAW learned XC requires the native kinetic-density evaluator")
         END IF
         ALLOCATE (state%paw_reconstruction(SIZE(kinds)))
         DO ikind = 1, SIZE(kinds)
            IF (.NOT. state%paw(ikind)%active) CYCLE
            CALL upf_inverse_kinetic_init(kinds(ikind)%sgp_potential%upf_data, state%paw_reconstruction(ikind))
         END DO
      END IF
      IF (kinetic) THEN
         ALLOCATE (state%kinetic_cache(SIZE(kinds)))
         DO ikind = 1, SIZE(kinds)
            IF (kinds(ikind)%ghost) CYCLE
            IF (state%paw(ikind)%active) CYCLE
            IF (ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
            IF (.NOT. kinds(ikind)%sgp_potential%upf_data%is_ultrasoft) CYCLE
            CALL upf_inverse_kinetic_init(kinds(ikind)%sgp_potential%upf_data, state%kinetic_cache(ikind))
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_scf_xc_reference

! **************************************************************************************************
!> \brief Evaluate the same atom residual for native energy, direct AO and background operators.
!> \param ks_env Current native inverse environment, supplying the accepted occupation matrices.
!> \param density Actual native XC spin densities, including the native frozen-core background.
!> \param xc_section Functional and density cutoffs shared with the native grid evaluation.
!> \param energy Globally reduced atom residual, to be stored as the native one-center XC energy.
!> \param potential Optional native unweighted XC potentials to receive the background transpose.
!> \param kinetic Optional native kinetic density, including the independently supplied core.
!> \param kinetic_potential Optional unweighted kinetic XC potentials receiving the same transpose.
!> \param context Optional independently owned basis state with prepared frames and original atomic data.
!>        It need not be installed as native SCF state. Its cached fields borrow the supplied PW grid.
!>        The caller maintains its density-evaluation stamp and any certified orbital factors.
!> \param density_matrices Independent unweighted AO densities in context's full k and spin order.
!>        Required with context. The native primary density and constraint caches are not used.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_evaluate(ks_env, density, xc_section, energy, potential, kinetic, kinetic_potential, &
                                             context, density_matrices)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: density(:)
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(dp), INTENT(OUT)                              :: energy
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: potential(:)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic(:)
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: kinetic_potential(:)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: context
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: density_matrices(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :)
      COMPLEX(dp), POINTER                               :: block_laplacian(:, :)
      INTEGER                                            :: block, core_components, deriv_id, hi, &
                                                            ik, lo, nao, nk, np, ns, smooth_id, &
                                                            spin
      INTEGER(KIND=int_8)                                :: core_bytes, field_bytes, retained_bytes
      LOGICAL                                            :: fields_only, valid, with_laplacian
      REAL(dp), ALLOCATABLE                              :: adjoint(:, :, :, :), core(:, :), &
                                                            core_gradient(:, :, :), &
                                                            core_laplacian(:, :), core_tau(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: density_ao(:, :)
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: background_kinetic(:), &
                                                            background_potential(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE   :: frames(:)
      TYPE(qs_upf_inverse_orbitals_type), POINTER        :: orbital_factors
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(skala_density_constraints_type), POINTER      :: density_constraints
      TYPE(skala_gpw_state_type), POINTER                :: skala_state
      TYPE(xc_rho_cflags_type)                           :: needs

      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho, cell=cell, para_env=para_env, &
                      skala_constraints=density_constraints, skala=skala_state)
      CALL comm%set_handle(para_env%get_handle())
      IF (PRESENT(context)) THEN
         CPASSERT(PRESENT(density_matrices))
         state => context
         NULLIFY (density_constraints)
      ELSE
         CPASSERT(.NOT. PRESENT(density_matrices))
         CPASSERT(ASSOCIATED(state) .AND. state%enabled)
      END IF
      IF (ALLOCATED(state%paw_reconstruction)) THEN
         IF (.NOT. xc_section_uses_native_skala_evaluator(xc_section)) THEN
            CPABORT("Inverse PAW learned XC requires the native Skala evaluator")
         END IF
      END IF
      CPASSERT(PRESENT(kinetic) .EQV. ALLOCATED(state%kinetic_cache))
      IF (PRESENT(potential)) THEN
         CPASSERT(PRESENT(kinetic) .EQV. PRESENT(kinetic_potential))
      END IF
      smooth_id = section_get_ival(xc_section, "XC_GRID%XC_SMOOTH_RHO")
      CALL frame_refs(state, frames, augmentation)
      nk = SIZE(frames)
      nao = SIZE(frames(1)%frame%coefficients, 2)
      ns = SIZE(density)
      needs = xc_functionals_get_needs(section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL"), &
                                       lsd=ns == 2, calc_potential=.TRUE.)
      with_laplacian = needs%laplace_rho .OR. needs%laplace_rho_spin
      deriv_id = section_get_ival(xc_section, "XC_GRID%XC_DERIV")
      IF (.NOT. qs_upf_inverse_xc_derivative_available(deriv_id, with_laplacian)) THEN
         CPABORT("Mixed UPF XC needs a grid density derivative and a PW Laplacian")
      END IF
      IF (PRESENT(kinetic)) THEN
         CPASSERT(SIZE(kinetic) == ns)
      END IF
      IF (PRESENT(kinetic_potential)) THEN
         CPASSERT(SIZE(kinetic_potential) == ns)
      END IF
      IF (.NOT. ALLOCATED(state%atom_grid%points)) CALL prepare_atom_grid(ks_env, state, frames(1)%frame, &
                                                                          xc_section_uses_native_skala_evaluator(xc_section))
      np = SIZE(state%atom_grid%weights)
      IF (.NOT. ALLOCATED(state%atom_grid%inverse_values) .AND. np > 0) THEN
         ! Reuse fixed-geometry fields across orbital trials. The inverse SCF reset
         ! releases this quadrature together with its defining frames. Larger sets
         ! keep the existing bounded-block evaluation without a persistent cache.
         field_bytes = 64_int_8*INT(np, int_8)*nao*nk
         IF (with_laplacian) field_bytes = field_bytes + 16_int_8*INT(np, int_8)*nao*nk
         IF (field_bytes <= max_xc_field_bytes) THEN
            ALLOCATE (state%atom_grid%inverse_values(np, nao, nk), &
                      state%atom_grid%inverse_gradients(np, nao, 3, nk))
            IF (with_laplacian) ALLOCATE (state%atom_grid%inverse_laplacians(np, nao, nk))
            NULLIFY (block_laplacian)
            block = qs_upf_inverse_block_size(frames(1)%frame)
            DO ik = 1, nk
               DO lo = 1, np, block
                  hi = MIN(np, lo + block - 1)
                  IF (with_laplacian) block_laplacian => state%atom_grid%inverse_laplacians(lo:hi, :, ik)
                  CALL qs_upf_inverse_evaluate(frames(ik)%frame, state%atom_grid%points(:, lo:hi), &
                                               state%atom_grid%inverse_values(lo:hi, :, ik), &
                                               state%atom_grid%inverse_gradients(lo:hi, :, :, ik), &
                                               laplacian=block_laplacian)
               END DO
            END DO
         END IF
      END IF
      IF (ALLOCATED(state%xc_matrices)) DEALLOCATE (state%xc_matrices)
      ALLOCATE (state%xc_matrices(nao, nao, nk, ns))
      IF (PRESENT(density_matrices)) THEN
         valid = ALL(SHAPE(density_matrices) == [nao, nao, nk, ns])
         CPASSERT(valid)
         state%xc_matrices(:, :, :, :) = density_matrices
      ELSE
         IF (.NOT. ASSOCIATED(state%bloch%kpoints)) CALL qs_rho_get(rho, rho_ao_kp=density_ao)
         DO spin = 1, ns
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
               state%xc_matrices(:, :, :, spin) = matrix
            ELSE
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, density_ao(spin, 1)%matrix, gamma)
               state%xc_matrices(:, :, 1, spin) = gamma
            END IF
         END DO
      END IF
      state%xc_grid => density(1)%pw_grid
      fields_only = .FALSE.
      IF (ASSOCIATED(density_constraints)) fields_only = skala_density_samples_only(density_constraints)
      CPASSERT(.NOT. (fields_only .AND. PRESENT(potential)))
      CALL qs_upf_inverse_xc_pw_fields(density, state%xc_fields, kinetic, smooth_id, with_laplacian, deriv_id, &
                                       include_gradient=.NOT. fields_only)
      ALLOCATE (core(np, ns), core_gradient(np, 3, ns))
      IF (PRESENT(kinetic)) ALLOCATE (core_tau(np, ns))
      core_components = 4
      IF (PRESENT(kinetic)) core_components = 5
      IF (with_laplacian) THEN
         core_components = core_components + 1
         ALLOCATE (core_laplacian(np, ns))
      END IF
      IF (ALLOCATED(state%xc_core)) THEN
         IF (ANY(SHAPE(state%xc_core) /= [np, core_components, ns])) DEALLOCATE (state%xc_core)
      END IF
      IF (ALLOCATED(state%xc_core)) THEN
         core(:, :) = state%xc_core(:, 1, :)
         core_gradient(:, :, :) = state%xc_core(:, 2:4, :)
         IF (PRESENT(kinetic)) core_tau(:, :) = state%xc_core(:, 5, :)
         IF (with_laplacian) core_laplacian(:, :) = state%xc_core(:, core_components, :)
      ELSE
         CALL core_fields(ks_env, state, core, core_gradient, kinetic=core_tau, laplacian=core_laplacian)
         retained_bytes = 0_int_8
         IF (ALLOCATED(state%atom_grid%inverse_values)) THEN
            retained_bytes = 16_int_8*(SIZE(state%atom_grid%inverse_values, KIND=int_8) + &
                                       SIZE(state%atom_grid%inverse_gradients, KIND=int_8))
         END IF
         IF (ALLOCATED(state%atom_grid%inverse_laplacians)) THEN
            retained_bytes = retained_bytes + 16_int_8*SIZE(state%atom_grid%inverse_laplacians, KIND=int_8)
         END IF
         core_bytes = 8_int_8*np*core_components*ns
         ! Share the existing fixed-geometry field budget. Oversized cases recompute.
         ! Geometry derivatives still evaluate the original radial response below.
         IF (core_bytes <= max_xc_field_bytes - retained_bytes) THEN
            ALLOCATE (state%xc_core(np, core_components, ns))
            state%xc_core(:, 1, :) = core
            state%xc_core(:, 2:4, :) = core_gradient
            IF (PRESENT(kinetic)) state%xc_core(:, 5, :) = core_tau
            IF (with_laplacian) state%xc_core(:, core_components, :) = core_laplacian
         END IF
      END IF
      NULLIFY (orbital_factors)
      IF (state%orbital_factors%density_evaluation == state%density_evaluations) THEN
         orbital_factors => state%orbital_factors
      END IF
      CALL qs_upf_inverse_xc_grid_evaluate(frames, augmentation, state%xc_matrices, state%xc_kweights, &
                                           state%atom_grid%points, state%atom_grid%weights, state%xc_fields, &
                                           state%xc_grid, cell, core, core_gradient, xc_section, ns == 2, &
                                           comm, state%xc, energy, adjoint, state%kinetic_cache, core_tau, state%atom_grid, &
                                           state%paw_reconstruction, density_constraints, &
                                           just_energy=.NOT. PRESENT(potential), orbital_factors=orbital_factors, &
                                           core_laplacian=core_laplacian, &
                                           skala_state=skala_state)
      IF (PRESENT(potential)) THEN
         CPASSERT(SIZE(potential) == ns)
         ALLOCATE (background_potential(ns))
         IF (PRESENT(kinetic_potential)) ALLOCATE (background_kinetic(ns))
         DO spin = 1, ns
            CALL background_potential(spin)%create(state%xc_grid)
            IF (PRESENT(kinetic_potential)) CALL background_kinetic(spin)%create(state%xc_grid)
         END DO
         CALL qs_upf_inverse_xc_pw_adjoint(adjoint, background_potential, background_kinetic, smooth_id, &
                                           with_laplacian, deriv_id)
         DO spin = 1, ns
            CPASSERT(ASSOCIATED(potential(spin)%pw_grid, state%xc_grid))
            potential(spin)%array = potential(spin)%array + background_potential(spin)%array
            CALL background_potential(spin)%release()
            IF (PRESENT(kinetic_potential)) THEN
               CPASSERT(ASSOCIATED(kinetic_potential(spin)%pw_grid, state%xc_grid))
               kinetic_potential(spin)%array = kinetic_potential(spin)%array + background_kinetic(spin)%array
               CALL background_kinetic(spin)%release()
            END IF
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_scf_xc_evaluate

! **************************************************************************************************
!> \brief Differentiate the native valence density and kinetic-density sources at fixed geometry.
!>        Retain the actual Gaussian soft source in GAPW and the original Fourier augmentation
!>        and inverse orbital fields in GPW/GAPW_XC. Mesh weights enter the summed sources once.
!>        Outputs live on the caller's XC grid, with the original reciprocal-grid transfer.
!>        Frozen-core fields have zero occupation response. Native accepted fields are not replaced.
!>        Without an independent kinetic cache, return a zero kinetic direction for LDA/GGA use.
!> \param ks_env Evaluated native inverse environment with its existing density grids and task lists.
!> \param matrices_direction Replicated unweighted Hermitian AO directions (AO,AO,k,spin).
!> \param density_direction Created native XC-grid density directions, overwritten.
!> \param kinetic_direction Created matching kinetic-density directions, overwritten.
!> \param context Optional independent basis representation with its own physical source grid.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_source_direction(ks_env, matrices_direction, density_direction, kinetic_direction, &
                                                     context)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: matrices_direction(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: density_direction(:), &
                                                            kinetic_direction(:)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), &
         OPTIONAL, TARGET                                :: context

      COMPLEX(dp), ALLOCATABLE                           :: projected(:, :), total_projected(:, :)
      INTEGER                                            :: ik, n, nk, nproj, ns, spin
      LOGICAL                                            :: valid
      REAL(dp), ALLOCATABLE                              :: weights(:)
      TYPE(pw_c1d_gs_type)                               :: density_g, kinetic_g
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: density, kinetic, partial, partial_tau
      TYPE(pw_r3d_rs_type), POINTER                      :: native_density(:)
      TYPE(qs_ks_env_type), POINTER                      :: native_ks
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_background_type)               :: gaussian
      TYPE(qs_upf_inverse_grid_type), POINTER            :: frame
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho)
      IF (PRESENT(context)) THEN
         state => context
         grid => state%source_grid
         CPASSERT(ASSOCIATED(grid))
         ns = SIZE(density_direction)
         CPASSERT(ns > 0)
      ELSE
         CPASSERT(ASSOCIATED(state))
         CPASSERT(state%enabled)
         CALL qs_rho_get(rho, rho_r=native_density)
         CPASSERT(ASSOCIATED(native_density))
         ns = SIZE(native_density)
         grid => native_density(1)%pw_grid
      END IF
      CALL source_frames(state, weights, augmentation)
      nk = SIZE(weights)
      frame => source_frame(state, 1)
      n = SIZE(frame%ao%coefficients, 2)
      valid = ALL(SHAPE(matrices_direction) == [n, n, nk, ns])
      CPASSERT(valid)
      CPASSERT(SIZE(density_direction) == ns)
      CPASSERT(SIZE(kinetic_direction) == ns)
      native_ks => ks_env
      CALL source_gaussian(state, gaussian)
      CALL density%create(grid)
      CALL kinetic%create(grid)
      IF (state%gaussian_background .OR. state%native_gaussian) THEN
         CALL density_g%create(grid)
         CALL kinetic_g%create(grid)
      END IF
      IF (.NOT. state%gaussian_background) THEN
         nproj = SIZE(frame%ao%coefficients, 1)
         ALLOCATE (projected(nproj, nproj), total_projected(nproj, nproj))
         CALL partial%create(grid)
         CALL partial_tau%create(grid)
      END IF
      DO spin = 1, ns
         CPASSERT(ASSOCIATED(density_direction(spin)%pw_grid))
         valid = ASSOCIATED(kinetic_direction(spin)%pw_grid, density_direction(spin)%pw_grid)
         CPASSERT(valid)
         IF (state%gaussian_background) THEN
            CALL qs_upf_inverse_background_collocate(gaussian, native_ks, matrices_direction(:, :, :, spin), &
                                                     density, density_g, kinetic=kinetic, kinetic_gspace=kinetic_g)
         ELSE
            density%array = 0.0_dp
            kinetic%array = 0.0_dp
            total_projected = CMPLX(0.0_dp, 0.0_dp, dp)
            DO ik = 1, nk
               frame => source_frame(state, ik)
               CALL qs_upf_inverse_grid_collocate_dense(frame, weights(ik)*matrices_direction(:, :, ik, spin), &
                                                        partial, tau=partial_tau, projector_density=projected, &
                                                        kinetic=state%kinetic_cache, &
                                                        orbital_fields=.NOT. state%native_gaussian)
               total_projected(:, :) = total_projected + projected
               density%array = density%array + partial%array
               kinetic%array = kinetic%array + partial_tau%array
            END DO
            ! The Fourier charge kernels carry no Bloch phase.
            frame => source_frame(state, 1)
            CALL qs_upf_inverse_augmentation_fourier_collocate(frame%ao, augmentation, total_projected, density)
            IF (state%native_gaussian) THEN
               CALL qs_upf_inverse_background_collocate(gaussian, native_ks, matrices_direction(:, :, :, spin), &
                                                        partial, density_g, kinetic=partial_tau, kinetic_gspace=kinetic_g)
               density%array = density%array + partial%array
               kinetic%array = kinetic%array + partial_tau%array
            END IF
         END IF
         CALL qs_upf_inverse_xc_transfer_real(density, density_direction(spin))
         IF (ALLOCATED(state%kinetic_cache)) THEN
            CALL qs_upf_inverse_xc_transfer_real(kinetic, kinetic_direction(spin))
         ELSE
            kinetic_direction(spin)%array = 0.0_dp
         END IF
      END DO
      CALL qs_upf_inverse_background_release(gaussian)
      CALL density%release()
      CALL kinetic%release()
      IF (state%gaussian_background .OR. state%native_gaussian) THEN
         CALL density_g%release()
         CALL kinetic_g%release()
      END IF
      IF (.NOT. state%gaussian_background) THEN
         CALL partial%release()
         CALL partial_tau%release()
      END IF
   END SUBROUTINE qs_upf_inverse_scf_xc_source_direction

! **************************************************************************************************
!> \brief Exact native AO transpose of the fixed-geometry XC density and kinetic-density sources.
!>        Potentials are unweighted energy derivatives on the caller's XC grid. Apply its original
!>        reciprocal transfer before the native source transpose. The native grid measure enters
!>        once and the returned per-k Hermitian operators do not carry mesh weights.
!> \param ks_env Evaluated native inverse environment with the same source task lists.
!> \param potential Density potential, after any spectral-gradient transpose.
!> \param kinetic_potential Matching kinetic-density potential.
!> \param operators New globally reduced AO source adjoints (AO,AO,k,spin).
!> \param context Optional independent basis representation, leaving primary density caches unchanged.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_source_adjoint(ks_env, potential, kinetic_potential, operators, context)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential(:), kinetic_potential(:)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: operators(:, :, :, :)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), &
         OPTIONAL, TARGET                                :: context

      COMPLEX(dp), ALLOCATABLE                           :: augmentation_operator(:, :), &
                                                            gaussian_operator(:, :, :), &
                                                            partial(:, :)
      INTEGER                                            :: axis, ik, n, nk, ns, spin
      LOGICAL                                            :: shared_augmentation, valid
      REAL(dp), ALLOCATABLE                              :: weights(:)
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: density, gradient(3), kinetic
      TYPE(pw_r3d_rs_type), POINTER                      :: native_density(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_background_type)               :: gaussian
      TYPE(qs_upf_inverse_grid_type), POINTER            :: frame, reference
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho)
      IF (PRESENT(context)) THEN
         state => context
         grid => state%source_grid
         CPASSERT(ASSOCIATED(grid))
         ns = SIZE(potential)
         CPASSERT(ns > 0)
      ELSE
         CPASSERT(ASSOCIATED(state))
         CPASSERT(state%enabled)
         CALL qs_rho_get(rho, rho_r=native_density)
         CPASSERT(ASSOCIATED(native_density))
         ns = SIZE(native_density)
         grid => native_density(1)%pw_grid
      END IF
      CALL source_frames(state, weights, augmentation)
      nk = SIZE(weights)
      frame => source_frame(state, 1)
      n = SIZE(frame%ao%coefficients, 2)
      reference => frame
      shared_augmentation = nk > 1 .AND. .NOT. state%gaussian_background
      IF (shared_augmentation) THEN
         DO ik = 2, nk
            frame => source_frame(state, ik)
            IF (.NOT. qs_upf_inverse_augmentation_same_geometry(reference%ao, frame%ao)) THEN
               shared_augmentation = .FALSE.
               EXIT
            END IF
         END DO
      END IF
      IF (shared_augmentation) THEN
         ALLOCATE (augmentation_operator(SIZE(reference%ao%coefficients, 1), SIZE(reference%ao%coefficients, 1)))
      END IF
      CPASSERT(SIZE(potential) == ns)
      CPASSERT(SIZE(kinetic_potential) == ns)
      ALLOCATE (operators(n, n, nk, ns))
      IF (state%gaussian_background .OR. state%native_gaussian) ALLOCATE (gaussian_operator(n, n, nk))
      CALL source_gaussian(state, gaussian)
      CALL density%create(grid)
      CALL kinetic%create(grid)
      DO axis = 1, 3
         CALL gradient(axis)%create(grid)
         gradient(axis)%array = 0.0_dp
      END DO
      DO spin = 1, ns
         CPASSERT(ASSOCIATED(potential(spin)%pw_grid))
         valid = ASSOCIATED(kinetic_potential(spin)%pw_grid, potential(spin)%pw_grid)
         CPASSERT(valid)
         CALL qs_upf_inverse_xc_transfer_real(potential(spin), density)
         IF (.NOT. ALLOCATED(state%kinetic_cache)) THEN
            CPASSERT(ALL(kinetic_potential(spin)%array == 0.0_dp))
         END IF
         CALL qs_upf_inverse_xc_transfer_real(kinetic_potential(spin), kinetic)
         operators(:, :, :, spin) = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (.NOT. state%gaussian_background) THEN
            ! Q and its potential integral have no Bloch phase. Reuse this same
            ! projector operator with each k point's own AO transformation.
            IF (shared_augmentation) THEN
               CALL qs_upf_inverse_augmentation_fourier_integrate(reference%ao, augmentation, density, gradient, &
                                                                  augmentation_operator)
            END IF
            DO ik = 1, nk
               frame => source_frame(state, ik)
               IF (shared_augmentation) THEN
                  CALL qs_upf_inverse_grid_integrate_dense(frame, density, gradient, kinetic, partial, &
                                                           projector_operator=augmentation_operator, &
                                                           kinetic=state%kinetic_cache, &
                                                           orbital_fields=.NOT. state%native_gaussian)
               ELSE
                  CALL qs_upf_inverse_grid_integrate_dense(frame, density, gradient, kinetic, partial, &
                                                           augmentation=augmentation, fourier_charge=.TRUE., &
                                                           kinetic=state%kinetic_cache, &
                                                           orbital_fields=.NOT. state%native_gaussian)
               END IF
               operators(:, :, ik, spin) = partial
            END DO
         END IF
         IF (state%gaussian_background .OR. state%native_gaussian) THEN
            CALL qs_upf_inverse_background_integrate(gaussian, potential=density, ao_operators=gaussian_operator, ks_env=ks_env)
            operators(:, :, :, spin) = operators(:, :, :, spin) + gaussian_operator
            IF (ALLOCATED(state%kinetic_cache)) THEN
               CALL qs_upf_inverse_background_integrate(gaussian, potential=kinetic, ao_operators=gaussian_operator, &
                                                        kinetic=.TRUE., ks_env=ks_env)
               operators(:, :, :, spin) = operators(:, :, :, spin) + gaussian_operator
            END IF
         END IF
      END DO
      CALL qs_upf_inverse_background_release(gaussian)
      CALL density%release()
      CALL kinetic%release()
      DO axis = 1, 3
         CALL gradient(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_xc_source_adjoint

! **************************************************************************************************
!> \brief Geometry transpose of the original valence density and kinetic-density source maps.
!>        Potentials are unweighted covectors at fixed fractional grid rows, after any spectral
!>        gradient transpose. Transfer them to the defining source grid before differentiating
!>        its native Gaussian, inverse and original-Q fields. Mesh weights enter once.
!>        Return integral(v_n delta n + v_tau delta tau) with the reference integration measure.
!>        The explicit functional measure, spectral-gradient strain and frozen-core responses
!>        remain separate. Density matrices and accepted primary XC caches are unchanged.
!> \param qs_env Native Gaussian geometry and task owners.
!> \param matrices Fixed original-coordinate Hermitian AO occupation matrices (AO,AO,k,spin).
!> \param potential Density covectors on their actual XC grid.
!> \param kinetic_potential Matching kinetic-density covectors, zero without a kinetic source.
!> \param atom_response Total Cartesian atomic motion, including affine cell motion.
!> \param cell_response Lattice derivative at fixed reduced k coordinates and image topology.
!> \param response Globally reduced directional source contraction, without a force minus sign.
!> \param context Optional independent original-UPF basis and source grid.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_source_geometry(qs_env, matrices, potential, kinetic_potential, atom_response, &
                                                    cell_response, response, context)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential(:), kinetic_potential(:)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), cell_response(3, 3)
      REAL(dp), INTENT(OUT)                              :: response
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: context

      COMPLEX(dp), ALLOCATABLE                           :: derivative(:, :), metric(:, :)
      INTEGER                                            :: axis, ik, info, n, nk, ns, spin
      LOGICAL                                            :: valid
      REAL(dp)                                           :: inverse_cell(3, 3), strain(3, 3), &
                                                            trace_strain, virial(3, 3)
      REAL(dp), ALLOCATABLE                              :: forces(:, :), relative_motion(:, :), &
                                                            weights(:)
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: density, density_response, gradient(3), &
                                                            kinetic, kinetic_response
      TYPE(pw_r3d_rs_type), POINTER                      :: native_density(:)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_background_type)               :: gaussian
      TYPE(qs_upf_inverse_grid_type), POINTER            :: frame
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_qs_env(qs_env, ks_env=ks_env)
      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho)
      IF (PRESENT(context)) THEN
         state => context
         grid => state%source_grid
      ELSE
         CPASSERT(ASSOCIATED(state))
         CPASSERT(state%enabled)
         CALL qs_rho_get(rho, rho_r=native_density)
         CPASSERT(ASSOCIATED(native_density))
         grid => native_density(1)%pw_grid
      END IF
      CPASSERT(ASSOCIATED(grid))
      CALL source_frames(state, weights, augmentation)
      nk = SIZE(weights)
      ns = SIZE(potential)
      frame => source_frame(state, 1)
      n = SIZE(frame%ao%coefficients, 2)
      valid = ALL(SHAPE(matrices) == [n, n, nk, ns]) .AND. SIZE(kinetic_potential) == ns .AND. ns > 0
      CPASSERT(valid)
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%ao%positions)))
      inverse_cell = frame%ao%cell
      CALL invmat(inverse_cell, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, inverse_cell)
      trace_strain = strain(1, 1) + strain(2, 2) + strain(3, 3)
      CALL source_gaussian(state, gaussian)
      CALL density%create(grid)
      CALL kinetic%create(grid)
      CALL density_response%create(grid)
      CALL kinetic_response%create(grid)
      DO axis = 1, 3
         CALL gradient(axis)%create(grid)
         gradient(axis)%array = 0.0_dp
      END DO
      IF (state%gaussian_background .OR. state%native_gaussian) THEN
         ALLOCATE (forces, MOLD=atom_response)
         ALLOCATE (relative_motion, SOURCE=atom_response - MATMUL(strain, frame%ao%positions))
      END IF
      response = 0.0_dp
      DO spin = 1, ns
         CPASSERT(ASSOCIATED(potential(spin)%pw_grid))
         valid = ASSOCIATED(kinetic_potential(spin)%pw_grid, potential(spin)%pw_grid)
         CPASSERT(valid)
         CALL qs_upf_inverse_xc_transfer_real(potential(spin), density)
         CALL qs_upf_inverse_xc_transfer_real(kinetic_potential(spin), kinetic)
         IF (.NOT. ALLOCATED(state%kinetic_cache)) THEN
            CPASSERT(ALL(kinetic%array == 0.0_dp))
         END IF
         IF (.NOT. state%gaussian_background) THEN
            ! The operator derivative includes the moving quadrature. Compensating
            ! potential directions remove that measure without changing the source map.
            density_response%array = -trace_strain*density%array
            kinetic_response%array = -trace_strain*kinetic%array
            BLOCK
               TYPE(qs_upf_inverse_grid_charge_type) :: charge
               DO ik = 1, nk
                  frame => source_frame(state, ik)
                  CALL qs_upf_inverse_grid_response(frame, augmentation, frame%ao%radial_q, density, gradient, kinetic, &
                                                    atom_response, cell_response, [0.0_dp, 0.0_dp, 0.0_dp], density_response, &
                                                    gradient, kinetic_response, derivative, metric, kinetic=state%kinetic_cache, &
                                                    orbital_fields=.NOT. state%native_gaussian, compute_metric=.FALSE., &
                                                    charge=charge)
                  response = response + weights(ik)*REAL(SUM(CONJG(matrices(:, :, ik, spin))*derivative), dp)
               END DO
            END BLOCK
         END IF
         IF (state%gaussian_background .OR. state%native_gaussian) THEN
            CALL qs_upf_inverse_background_geometry(gaussian, qs_env, matrices(:, :, :, spin), density, forces, virial)
            response = response - SUM(forces*relative_motion) - SUM(virial*strain)
            IF (ALLOCATED(state%kinetic_cache)) THEN
               CALL qs_upf_inverse_background_geometry(gaussian, qs_env, matrices(:, :, :, spin), kinetic, &
                                                       forces, virial, kinetic=.TRUE.)
               response = response - SUM(forces*relative_motion) - SUM(virial*strain)
            END IF
         END IF
      END DO
      CALL qs_upf_inverse_background_release(gaussian)
      CALL density%release()
      CALL kinetic%release()
      CALL density_response%release()
      CALL kinetic_response%release()
      DO axis = 1, 3
         CALL gradient(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_xc_source_geometry

! **************************************************************************************************
!> \brief Borrow the original density-source frame for one globally indexed k point.
!> \param state ...
!> \param ik ...
!> \return ...
! **************************************************************************************************
   FUNCTION source_frame(state, ik) RESULT(frame)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), POINTER :: state
      INTEGER, INTENT(IN)                                :: ik
      TYPE(qs_upf_inverse_grid_type), POINTER            :: frame

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         frame => state%bloch%frames(ik)
      ELSE
         CPASSERT(ik == 1)
         frame => state%frame
      END IF
   END FUNCTION source_frame

! **************************************************************************************************
!> \brief Read mesh weights and original augmentation without replacing accepted density caches.
!> \param state ...
!> \param weights ...
!> \param augmentation ...
! **************************************************************************************************
   SUBROUTINE source_frames(state, weights, augmentation)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), POINTER :: state
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: weights(:)
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         ALLOCATE (weights, SOURCE=state%bloch%weights)
         augmentation => state%bloch%augmentation
      ELSE
         ALLOCATE (weights(1), SOURCE=1.0_dp)
         augmentation => state%augmentation
      END IF
   END SUBROUTINE source_frames

! **************************************************************************************************
!> \brief Own scratch Gaussian images for the exact native source convention.
!> \param state ...
!> \param gaussian ...
! **************************************************************************************************
   SUBROUTINE source_gaussian(state, gaussian)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_background_type), INTENT(OUT)  :: gaussian

      IF (state%gaussian_background) THEN
         IF (ASSOCIATED(state%coulomb)) THEN
            CPASSERT(state%coulomb%ready)
            CALL qs_upf_inverse_background_scratch(state%coulomb%background, gaussian)
         ELSE
            CPASSERT(.NOT. state%enabled)
            CPASSERT(state%basis_type == 'AUX_FIT')
            CPASSERT(ASSOCIATED(state%source_grid))
            CALL qs_upf_inverse_background_scratch(state%gaussian, gaussian)
         END IF
      ELSE IF (state%native_gaussian) THEN
         CALL qs_upf_inverse_background_scratch(state%gaussian, gaussian)
      END IF
   END SUBROUTINE source_gaussian

! **************************************************************************************************
!> \brief Original real/reciprocal grid transfer shared by a source and its weighted adjoint.
!> \param source ...
!> \param TARGET ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_transfer_real(source, TARGET)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: source
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: target

      TYPE(pw_c1d_gs_type)                               :: source_g, target_g

      CPASSERT(ASSOCIATED(source%pw_grid))
      CPASSERT(ASSOCIATED(target%pw_grid))
      IF (pw_grid_compare(source%pw_grid, target%pw_grid)) THEN
         target%array = source%array
      ELSE
         CALL source_g%create(source%pw_grid)
         CALL target_g%create(target%pw_grid)
         CALL pw_transfer(source, source_g)
         CALL pw_real_transfer(source_g, target_g)
         CALL pw_transfer(target_g, TARGET)
         CALL source_g%release()
         CALL target_g%release()
      END IF
   END SUBROUTINE qs_upf_inverse_xc_transfer_real

! **************************************************************************************************
!> \brief Native fixed-geometry response of the exact-minus-background XC functional.
!>        Preserve the original atomic fields and the signed interpolation and spectral adjoints.
!>        Core fields are fixed. The caller supplies matching unweighted AO and native XC-grid
!>        density directions, and subsequently integrates the returned background potentials
!>        with the original source-density transpose. This does not include the positive global
!>        grid kernel, Hartree or other electronic terms. Selected nonsmooth limits require their
!>        common-tangent and normal responses and are not treated by this branchwise operation.
!> \param ks_env Evaluated native inverse environment at the unperturbed physical density.
!> \param matrices_direction Unweighted Hermitian AO occupation-matrix directions (AO,AO,k,spin).
!> \param density_direction Matching native XC-grid density directions, without frozen-core changes.
!> \param kinetic_direction Matching native kinetic-density directions, with the original factor one half.
!> \param xc_section The same functional and numerical thresholds as the unperturbed evaluation.
!> \param operators_direction New globally reduced direct atomic AO operator responses, without k weights.
!> \param potential_direction Created native potentials receiving the negative background density response.
!> \param kinetic_potential_direction Created native potentials receiving its kinetic-density response.
!> \param density_tangent Native density-floor response used only between feasible tangent projections.
!> \param orbital_direction Optional original coefficient and occupation responses of matrices_direction.
!> \param context Optional independent auxiliary basis and XC state.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_model_response(ks_env, matrices_direction, density_direction, &
                                                   kinetic_direction, xc_section, operators_direction, &
                                                   potential_direction, kinetic_potential_direction, density_tangent, &
                                                   orbital_direction, context)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: matrices_direction(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: density_direction(:), &
                                                            kinetic_direction(:)
      TYPE(section_vals_type), POINTER                   :: xc_section
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT) :: operators_direction(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: potential_direction(:), &
                                                            kinetic_potential_direction(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: density_tangent
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_direction
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: context

      INTEGER                                            :: deriv_id, nao, nk, ns, selected, &
                                                            smooth_id, spin
      LOGICAL                                            :: tangent, valid, with_laplacian
      REAL(dp), ALLOCATABLE                              :: adjoint(:, :, :, :), &
                                                            fields_direction(:, :, :, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE   :: frames(:)
      TYPE(qs_upf_inverse_orbitals_type), POINTER        :: orbital_factors
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_upf_inverse_xc_type)                       :: response
      TYPE(skala_density_constraints_type), POINTER      :: constraints
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      tangent = .FALSE.
      IF (PRESENT(density_tangent)) tangent = density_tangent
      CALL get_ks_env(ks_env, upf_inverse=state, cell=cell, para_env=para_env, skala_constraints=constraints, skala=skala_state)
      IF (PRESENT(context)) THEN
         state => context
         NULLIFY (constraints)
      END IF
      CPASSERT(ASSOCIATED(state))
      IF (PRESENT(context)) THEN
         CPASSERT(state%basis_type == 'AUX_FIT')
         CPASSERT(ASSOCIATED(state%source_grid))
         CPASSERT(.NOT. state%xc%kinetic .OR. ALLOCATED(state%kinetic_cache))
      ELSE
         CPASSERT(state%enabled)
         CPASSERT(ALLOCATED(state%kinetic_cache) .EQV. state%xc%kinetic)
      END IF
      CPASSERT(ASSOCIATED(state%xc_grid))
      CPASSERT(ALLOCATED(state%xc_matrices))
      CPASSERT(ALLOCATED(state%xc_fields))
      CPASSERT(ALLOCATED(state%xc%density))
      IF (ASSOCIATED(constraints)) THEN
         selected = skala_density_constraints_count(constraints)
         CPASSERT(selected == 0 .OR. tangent)
      END IF
      deriv_id = section_get_ival(xc_section, "XC_GRID%XC_DERIV")
      smooth_id = section_get_ival(xc_section, "XC_GRID%XC_SMOOTH_RHO")
      nao = SIZE(state%xc_matrices, 1)
      nk = SIZE(state%xc_matrices, 3)
      ns = SIZE(state%xc_matrices, 4)
      valid = ALL(SHAPE(matrices_direction) == [nao, nao, nk, ns])
      CPASSERT(valid)
      CPASSERT(SIZE(density_direction) == ns)
      CPASSERT(SIZE(kinetic_direction) == ns)
      CPASSERT(SIZE(potential_direction) == ns)
      CPASSERT(SIZE(kinetic_potential_direction) == ns)
      DO spin = 1, ns
         CPASSERT(ASSOCIATED(density_direction(spin)%pw_grid, state%xc_grid))
         CPASSERT(ASSOCIATED(kinetic_direction(spin)%pw_grid, state%xc_grid))
         CPASSERT(ASSOCIATED(potential_direction(spin)%pw_grid, state%xc_grid))
         IF (.NOT. (ASSOCIATED(kinetic_potential_direction(spin)%pw_grid, state%xc_grid))) THEN
            CPABORT("Inconsistent XC response grid")
         END IF
      END DO
      CALL comm%set_handle(para_env%get_handle())
      CALL frame_refs(state, frames, augmentation)
      NULLIFY (orbital_factors)
      IF (PRESENT(orbital_direction)) THEN
         valid = state%orbital_factors%density_evaluation == state%density_evaluations
         CPASSERT(valid)
         valid = orbital_direction%density_evaluation == state%density_evaluations
         CPASSERT(valid)
         orbital_factors => state%orbital_factors
      END IF
      with_laplacian = ALLOCATED(state%xc%laplacian)
      IF (state%xc%kinetic) THEN
         CALL qs_upf_inverse_xc_pw_fields(density_direction, fields_direction, kinetic_direction, smooth_id, &
                                          with_laplacian, deriv_id)
      ELSE
         CALL qs_upf_inverse_xc_pw_fields(density_direction, fields_direction, xc_smooth_id=smooth_id, &
                                          laplacian=with_laplacian, xc_deriv_id=deriv_id)
      END IF
      CALL qs_upf_inverse_xc_grid_model_response(frames, augmentation, matrices_direction, state%xc_kweights, &
                                                 state%atom_grid%points, state%atom_grid%weights, state%xc, &
                                                 state%xc_fields, fields_direction, state%xc_grid, cell, xc_section, &
                                                 comm, response, adjoint, state%kinetic_cache, state%atom_grid, &
                                                 state%paw_reconstruction, orbital_factors, orbital_direction, &
                                                 skala_state=skala_state)
      IF (state%xc%kinetic) THEN
         CALL qs_upf_inverse_xc_pw_adjoint(adjoint, potential_direction, kinetic_potential_direction, smooth_id, &
                                           with_laplacian, deriv_id)
      ELSE
         CALL qs_upf_inverse_xc_pw_adjoint(adjoint, potential_direction, xc_smooth_id=smooth_id, &
                                           laplacian=with_laplacian, xc_deriv_id=deriv_id)
         DO spin = 1, ns
            kinetic_potential_direction(spin)%array = 0.0_dp
         END DO
      END IF
      CALL MOVE_ALLOC(response%operators, operators_direction)
   END SUBROUTINE qs_upf_inverse_scf_xc_model_response

! **************************************************************************************************
!> \brief Atom XC geometry response after the native folded source-density response is accounted for.
!>        The folded background potential already differentiates the native valence/core source.
!>        Here retain its spectral-gradient lattice response and the moving interpolation, original
!>        core, inverse transformation and atom partition. No PW measure Jacobian is added here.
!> \param ks_env ...
!> \param atom_response ...
!> \param cell_response ...
!> \param reduced_k_response ...
!> \param response Globally reduced additional energy gradient.
!> \param coefficients_response Optional defining-frame responses in global k order for this geometry variation.
!> \param context Optional independent basis state previously evaluated with its own AO density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_response(ks_env, atom_response, cell_response, reduced_k_response, response, &
                                             coefficients_response, context)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response
      COMPLEX(dp), INTENT(IN), OPTIONAL, TARGET          :: coefficients_response(:, :, :)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: context

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_upf_inverse_scf_xc_response'

      COMPLEX(dp), ALLOCATABLE, TARGET                   :: owned_coefficients(:, :, :)
      COMPLEX(dp), POINTER                               :: coefficients(:, :, :)
      INTEGER                                            :: ik, nao, nk, np, nproj, ns, timing_handle
      REAL(dp)                                           :: strain(3, 3)
      REAL(dp), ALLOCATABLE :: background_weights(:), core(:, :), core_gradient(:, :, :), &
         core_laplacian(:, :), core_tau(:, :), defining_points(:, :), defining_weights(:), &
         fields(:, :, :, :), points(:, :), weights(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE   :: frames(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      response = 0.0_dp
      CALL get_ks_env(ks_env, upf_inverse=state, cell=cell, para_env=para_env)
      IF (PRESENT(context)) state => context
      CALL comm%set_handle(para_env%get_handle())
      CPASSERT(ASSOCIATED(state))
      IF (.NOT. ASSOCIATED(state%xc_grid)) RETURN
      CALL timeset(routineN, timing_handle)
      CALL frame_refs(state, frames, augmentation)
      frame => frames(1)%frame
      nk = SIZE(frames)
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      np = SIZE(state%atom_grid%weights)
      ns = SIZE(state%xc_matrices, 4)
      ALLOCATE (points(3, np), weights(np), background_weights(np), core(np, ns), core_gradient(np, 3, ns))
      IF (state%xc%kinetic) ALLOCATE (core_tau(np, ns))
      IF (ALLOCATED(state%xc%laplacian)) ALLOCATE (core_laplacian(np, ns))
      CALL qs_upf_inverse_atom_grid_response(state%atom_grid, atom_response, cell_response, points, weights, &
                                             background_weights)
      strain = MATMUL(cell_response, cell%h_inv)
      IF (PRESENT(coefficients_response)) THEN
         CPASSERT(ALL(SHAPE(coefficients_response) == [nproj, nao, nk]))
         coefficients => coefficients_response
      ELSE
         ALLOCATE (owned_coefficients(nproj, nao, nk))
         coefficients => owned_coefficients
         DO ik = 1, nk
            frame => frames(ik)%frame
            ALLOCATE (defining_points(3, SIZE(frame%weights)), defining_weights(SIZE(frame%weights)))
            defining_points(:, :) = MATMUL(strain, frame%points)
            defining_weights(:) = (strain(1, 1) + strain(2, 2) + strain(3, 3))*frame%weights
            CALL qs_upf_inverse_response(frame, defining_points, atom_response, cell_response, reduced_k_response(:, ik), &
                                         defining_weights, coefficients(:, :, ik))
            DEALLOCATE (defining_points, defining_weights)
         END DO
      END IF
      ! Only strain changes the Fourier operators at fixed grid indices.
      ! Atomic displacements still differentiate the interpolation point positions.
      IF (ANY(strain /= 0.0_dp)) THEN
         ALLOCATE (fields, MOLD=state%xc_fields)
         fields = 0.0_dp
         CALL qs_upf_inverse_xc_pw_geometry(state%xc_fields, state%xc_grid, strain, ns, fields, &
                                            laplacian=ALLOCATED(core_laplacian))
      END IF
      CALL core_fields(ks_env, state, core, core_gradient, points, atom_response, cell_response, core_tau, core_laplacian)
      CALL qs_upf_inverse_xc_grid_response(frames, augmentation, state%xc_matrices, state%xc_kweights, &
                                           state%atom_grid%points, state%atom_grid%weights, state%xc, state%xc_fields, &
                                           fields, state%xc_grid, cell, points, weights, atom_response, cell_response, &
                                           reduced_k_response, coefficients, core, core_gradient, comm, response, &
                                           state%kinetic_cache, core_tau, state%paw_reconstruction, background_weights, &
                                           core_laplacian)
      CALL timestop(timing_handle)
   END SUBROUTINE qs_upf_inverse_scf_xc_response

! **************************************************************************************************
!> \brief Borrow each defining inverse frame in the same global k order used by the native density.
!> \param state ...
!> \param frames ...
!> \param augmentation ...
! **************************************************************************************************
   SUBROUTINE frame_refs(state, frames, augmentation)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation

      INTEGER                                            :: ik, nk

      nk = 1
      IF (ASSOCIATED(state%bloch%kpoints)) nk = SIZE(state%bloch%weights)
      ALLOCATE (frames(nk))
      IF (.NOT. ALLOCATED(state%xc_kweights)) ALLOCATE (state%xc_kweights(nk))
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         DO ik = 1, nk
            frames(ik)%frame => state%bloch%frames(ik)%ao
         END DO
         state%xc_kweights(:) = state%bloch%weights
         augmentation => state%bloch%augmentation
      ELSE
         frames(1)%frame => state%frame%ao
         state%xc_kweights = 1.0_dp
         augmentation => state%augmentation
      END IF
   END SUBROUTINE frame_refs

! **************************************************************************************************
!> \brief Reuse native radial/Lebedev grids with fixed support from basis and original radial fields.
!> \param ks_env ...
!> \param state ...
!> \param frame ...
!> \param atom_blocks Keep complete local feature blocks for a nonlocal functional.
! **************************************************************************************************
   SUBROUTINE prepare_atom_grid(ks_env, state, frame, atom_blocks)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      LOGICAL, INTENT(IN)                                :: atom_blocks

      CHARACTER(LEN=256)                                 :: core_reason
      INTEGER                                            :: atom, exponent, ikind, ll, m, quadrature
      INTEGER, ALLOCATABLE                               :: kind_of(:), nct(:)
      LOGICAL                                            :: core_available
      REAL(dp)                                           :: ae_radius, core_radius
      REAL(dp), ALLOCATABLE                              :: coefficients(:, :), core_tau(:), &
                                                            native_radius(:), support(:), widths(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_atom_grid_ref_type), &
         ALLOCATABLE                                     :: grids(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms, cell=cell, para_env=para_env, &
                      dft_control=control)
      CALL comm%set_handle(para_env%get_handle())
      quadrature = control%qs_control%gapw_control%quadrature
      ! GPW USPP may first need the angular reference group when Skala selects ATOM_COMPOSITE.
      IF (atom_blocks .AND. .NOT. ALLOCATED(state%angular_rotations)) THEN
         CALL qs_upf_reference_rotations(cell, control%qs_control%upf_angular_reference_cell, kinds, &
                                         .TRUE., state%angular_rotations)
      END IF
      ALLOCATE (grids(SIZE(kinds)), state%core_cache(SIZE(kinds)), state%core_kinetic_cache(SIZE(kinds)), &
                kind_of(SIZE(atoms)), support(SIZE(atoms)))
      ALLOCATE (native_radius(SIZE(kinds)), SOURCE=0.0_dp)
      CALL init_lebedev_grids()
      DO ikind = 1, SIZE(kinds)
         CALL qs_upf_atom_kind_grid(kinds(ikind), quadrature, grid)
         grids(ikind)%grid => grid
         IF (ALLOCATED(state%angular_rotations)) THEN
            ll = get_number_of_lebedev_grid(n=grid%ng_sphere)
            ASSOCIATE (rows => grids(ikind))
               CALL lebedev_rotational_average(ll, rows%directions, rows%angular_weights, state%angular_rotations)
               IF (SIZE(rows%angular_weights) == grid%ng_sphere) THEN
                  DEALLOCATE (rows%directions, rows%angular_weights)
               ELSE
                  rows%angular_weights = fourpi*rows%angular_weights
               END IF
            END ASSOCIATE
         END IF
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) THEN
            ! Retain the original Gaussian core, rather than tabulating or refitting it.
            ! Its kinetic-density convention remains the existing native NC convention.
            CALL get_nlcc_gaussians(kinds(ikind), widths, nct, coefficients)
            DO exponent = 1, SIZE(widths)
               DO m = 1, nct(exponent)
                  IF (coefficients(m, exponent) == 0.0_dp) CYCLE
                  native_radius(ikind) = MAX(native_radius(ikind), &
                                             exp_radius(2*m - 2, 1.0_dp/(2.0_dp*widths(exponent)**2), &
                                                        control%qs_control%eps_rho_rspace, &
                                                        coefficients(m, exponent)/widths(exponent)**(2*m - 2)))
               END DO
            END DO
            CYCLE
         END IF
         ! The reconstructed PAW core has its own radial fields and support.
         IF (state%paw(ikind)%active .AND. ALLOCATED(state%paw_reconstruction)) CYCLE
         ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
            IF (ALLOCATED(pot%rho_nlcc)) THEN
               IF (ANY(pot%rho_nlcc /= 0.0_dp)) CALL upf_core_radial_init(pot%r, pot%rho_nlcc, state%core_cache(ikind))
            END IF
            ! An independent basis functional may need tau even when the primary one does not.
            IF (ALLOCATED(state%kinetic_cache) .AND. (upf_uses_model_core_tau(pot) .OR. pot%is_paw)) THEN
               IF (state%paw(ikind)%active) THEN
                  IF (ALLOCATED(core_tau)) DEALLOCATE (core_tau)
                  ALLOCATE (core_tau, SOURCE=state%paw(ikind)%xcgrid%core_kinetic%kinetic(:, 2))
               ELSE
                  CALL upf_nlcc_kinetic(pot, core_tau, core_available, core_reason)
                  IF (.NOT. core_available) CPABORT(TRIM(core_reason))
               END IF
               IF (ANY(core_tau /= 0.0_dp)) CALL upf_core_radial_init(pot%r, core_tau, state%core_kinetic_cache(ikind))
            END IF
         END ASSOCIATE
      END DO
      CALL deallocate_lebedev_grids()
      core_radius = MAX(MAXVAL(state%core_cache%radius), MAXVAL(state%core_kinetic_cache%radius), MAXVAL(native_radius))
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         kind_of(atom) = ikind
         basis => frame%bases(atom)%gto_basis_set
         CPASSERT(ASSOCIATED(basis))
         support(atom) = MAX(basis%kind_radius, frame%beta_cache(ikind)%radius, &
                             frame%delta_cache(ikind)%radius, state%core_cache(ikind)%radius, &
                             state%core_kinetic_cache(ikind)%radius, native_radius(ikind))
         IF (ALLOCATED(state%paw_reconstruction) .AND. state%paw(ikind)%active) THEN
            ae_radius = state%paw(ikind)%xcgrid%core_kinetic%ae_support_radius
            IF (state%paw(ikind)%xcgrid%has_ae_core) THEN
               ae_radius = MAX(ae_radius, state%paw(ikind)%xcgrid%r(state%paw(ikind)%xcgrid%core_support_index))
            END IF
            support(atom) = MAX(support(atom), ae_radius)
            core_radius = MAX(core_radius, ae_radius)
         END IF
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            support(atom) = MAX(support(atom), state%bloch%augmentation%kinds(ikind)%realspace_radius)
         ELSE
            support(atom) = MAX(support(atom), state%augmentation%kinds(ikind)%realspace_radius)
         END IF
         support(atom) = support(atom)/0.75_dp
      END DO
      CALL qs_upf_inverse_atom_grid_prepare(frame%positions, cell, kind_of, grids, support, comm, state%atom_grid, &
                                            atom_blocks=atom_blocks)
      ! The core image bounds also cover atom rows outside the defining physical-cell grid.
      CALL prepare_core_images(frame%positions, support, cell, &
                               core_radius, state%core_images)
   END SUBROUTINE prepare_atom_grid

! **************************************************************************************************
!> \brief Enumerate core images reaching any supported atom row, at fixed topology during responses.
!> \param positions ...
!> \param support ...
!> \param cell ...
!> \param radius ...
!> \param images ...
! **************************************************************************************************
   SUBROUTINE prepare_core_images(positions, support, cell, radius, images)
      REAL(dp), INTENT(IN)                               :: positions(:, :), support(:)
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), INTENT(IN)                               :: radius
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: images(:, :)

      INTEGER                                            :: axis, i, j, k, lower(3), row, upper(3)
      REAL(dp)                                           :: reach
      REAL(dp), ALLOCATABLE                              :: fractional(:, :)

      ALLOCATE (fractional(3, SIZE(positions, 2)))
      fractional(:, :) = MATMUL(cell%h_inv, positions)
      DO axis = 1, 3
         reach = (MAXVAL(support) + radius)*SQRT(SUM(cell%h_inv(axis, :)**2))
         upper(axis) = CEILING(MAXVAL(fractional(axis, :)) - MINVAL(fractional(axis, :)) + reach)
         lower(axis) = -upper(axis)
      END DO
      ALLOCATE (images(3, PRODUCT(upper - lower + 1)))
      row = 0
      DO k = lower(3), upper(3)
         DO j = lower(2), upper(2)
            DO i = lower(1), upper(1)
               row = row + 1
               images(:, row) = [i, j, k]
            END DO
         END DO
      END DO
   END SUBROUTINE prepare_core_images

! **************************************************************************************************
!> \brief Original frozen-core point fields or their complete moving-point geometry response.
!> \param ks_env ...
!> \param state ...
!> \param density ...
!> \param gradient ...
!> \param point_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param kinetic Optional independently supplied core kinetic density or its geometry response.
!> \param laplacian Optional Laplacian of the model core density or its geometry response.
! **************************************************************************************************
   SUBROUTINE core_fields(ks_env, state, density, gradient, point_response, atom_response, cell_response, kinetic, laplacian)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      REAL(dp), INTENT(OUT)                              :: density(:, :), gradient(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: kinetic(:, :), laplacian(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: dg(:, :, :), dv(:, :), laplace(:, :), &
                                                            spatial(:, :, :), value(:, :)
      INTEGER                                            :: atom, axis, block, hi, ikind, image, lo, &
                                                            m, np, point, spin
      INTEGER, ALLOCATABLE                               :: nct(:)
      LOGICAL                                            :: reconstruct_core
      REAL(dp) :: atom_lower(3), atom_upper(3), displacement(3), image_shift(3), lower(3), &
         motion(3), radius, rho, rho_gradient(3), rho_hessian(3, 3), tau, tau_gradient(3), upper(3)
      REAL(dp), ALLOCATABLE :: coefficients(:, :), native_density(:), native_gradient(:, :), &
         native_hessian(:, :, :), native_points(:, :), widths(:)
      REAL(dp), ALLOCATABLE, TARGET :: native_laplacian(:), native_laplacian_gradient(:, :)
      REAL(dp), POINTER                                  :: block_laplacian(:), &
                                                            block_laplacian_gradient(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, particle_set=atoms, cell=cell, qs_kind_set=kinds)
      np = SIZE(density, 1)
      lower = MINVAL(state%atom_grid%points, DIM=2)
      upper = MAXVAL(state%atom_grid%points, DIM=2)
      density = 0.0_dp
      gradient = 0.0_dp
      IF (PRESENT(kinetic)) THEN
         CPASSERT(ALL(SHAPE(kinetic) == SHAPE(density)))
         kinetic = 0.0_dp
      END IF
      ALLOCATE (value(np, 1), spatial(np, 1, 3), dv(np, 1), dg(np, 1, 3))
      block = MAX(1, MIN(1024, np))
      ALLOCATE (native_points(3, block), native_density(block), native_gradient(block, 3))
      IF (PRESENT(point_response)) ALLOCATE (native_hessian(block, 3, 3))
      NULLIFY (block_laplacian, block_laplacian_gradient)
      IF (PRESENT(laplacian)) THEN
         CPASSERT(ALL(SHAPE(laplacian) == SHAPE(density)))
         CPASSERT(.NOT. ALLOCATED(state%paw_reconstruction))
         laplacian = 0.0_dp
         ALLOCATE (laplace(np, 1))
         IF (PRESENT(point_response)) THEN
            ALLOCATE (native_laplacian_gradient(block, 3))
         ELSE
            ALLOCATE (native_laplacian(block))
         END IF
      END IF
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         reconstruct_core = ALLOCATED(state%paw_reconstruction) .AND. state%paw(ikind)%active
         IF (ALLOCATED(laplace)) laplace = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) THEN
            IF (kinds(ikind)%ghost) CYCLE
            CALL get_nlcc_gaussians(kinds(ikind), widths, nct, coefficients)
            IF (SIZE(widths) == 0) CYCLE
            value = CMPLX(0.0_dp, 0.0_dp, dp)
            spatial = CMPLX(0.0_dp, 0.0_dp, dp)
            DO image = 1, SIZE(state%core_images, 2)
               displacement = atoms(atom)%r + MATMUL(cell%hmat, REAL(state%core_images(:, image), dp))
               IF (PRESENT(point_response)) THEN
                  CPASSERT(PRESENT(atom_response))
                  CPASSERT(PRESENT(cell_response))
                  motion = atom_response(:, atom) + MATMUL(cell_response, REAL(state%core_images(:, image), dp))
               END IF
               DO lo = 1, np, block
                  hi = MIN(np, lo + block - 1)
                  m = hi - lo + 1
                  native_points(:, :m) = state%atom_grid%points(:, lo:hi) - SPREAD(displacement, 2, m)
                  IF (PRESENT(point_response)) THEN
                     IF (ALLOCATED(native_laplacian_gradient)) THEN
                        block_laplacian_gradient => native_laplacian_gradient(:m, :)
                     END IF
                     CALL nlcc_gaussian_fields(widths, nct, coefficients, native_points(:, :m), native_density(:m), &
                                               native_gradient(:m, :), native_hessian(:m, :, :), &
                                               laplacian_gradient=block_laplacian_gradient)
                     native_points(:, :m) = point_response(:, lo:hi) - SPREAD(motion, 2, m)
                     value(lo:hi, 1) = value(lo:hi, 1) + SUM(native_gradient(:m, :)*TRANSPOSE(native_points(:, :m)), DIM=2)
                     IF (ALLOCATED(laplace)) laplace(lo:hi, 1) = laplace(lo:hi, 1) + &
                                                                SUM(block_laplacian_gradient*TRANSPOSE(native_points(:, :m)), DIM=2)
                     DO axis = 1, 3
                        spatial(lo:hi, 1, axis) = spatial(lo:hi, 1, axis) + &
                                                  SUM(native_hessian(:m, axis, :)*TRANSPOSE(native_points(:, :m)), DIM=2)
                     END DO
                  ELSE
                     IF (ALLOCATED(native_laplacian)) block_laplacian => native_laplacian(:m)
                     CALL nlcc_gaussian_fields(widths, nct, coefficients, native_points(:, :m), native_density(:m), &
                                               native_gradient(:m, :), laplacian=block_laplacian)
                     IF (ALLOCATED(laplace)) laplace(lo:hi, 1) = laplace(lo:hi, 1) + block_laplacian
                     value(lo:hi, 1) = value(lo:hi, 1) + native_density(:m)
                     spatial(lo:hi, 1, :) = spatial(lo:hi, 1, :) + native_gradient(:m, :)
                  END IF
               END DO
            END DO
         ELSE IF (state%core_cache(ikind)%nproj == 0 .AND. .NOT. reconstruct_core) THEN
            CYCLE
         ELSE IF (reconstruct_core) THEN
            IF (.NOT. state%paw(ikind)%xcgrid%has_ae_core) CYCLE
            radius = state%paw(ikind)%xcgrid%r(state%paw(ikind)%xcgrid%core_support_index)
            atom_lower = lower - atoms(atom)%r
            atom_upper = upper - atoms(atom)%r
            value = CMPLX(0.0_dp, 0.0_dp, dp)
            spatial = CMPLX(0.0_dp, 0.0_dp, dp)
            DO image = 1, SIZE(state%core_images, 2)
               image_shift = MATMUL(cell%hmat, REAL(state%core_images(:, image), dp))
               IF (.NOT. qs_upf_inverse_augmentation_has_support(image_shift, radius, atom_lower, atom_upper)) CYCLE
               DO point = 1, np
                  displacement = state%atom_grid%points(:, point) - atoms(atom)%r - image_shift
                  CALL paw_xc_ae_core_cartesian(state%paw(ikind)%xcgrid, displacement, rho, rho_gradient, rho_hessian)
                  IF (PRESENT(point_response)) THEN
                     CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
                     motion = point_response(:, point) - atom_response(:, atom) - &
                              MATMUL(cell_response, REAL(state%core_images(:, image), dp))
                     rho = DOT_PRODUCT(rho_gradient, motion)
                     rho_gradient = MATMUL(rho_hessian, motion)
                  END IF
                  value(point, 1) = value(point, 1) + rho
                  spatial(point, 1, :) = spatial(point, 1, :) + rho_gradient
               END DO
            END DO
         ELSE IF (PRESENT(point_response)) THEN
            CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
            CALL upf_radial_fields_periodic(state%core_cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial, dv, dg, &
                                            point_response, atom_response(:, atom), cell_response, laplacian_response=laplace)
            value(:, :) = dv
            spatial(:, :, :) = dg
         ELSE
            CALL upf_radial_fields_periodic(state%core_cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial, &
                                            laplacian=laplace)
         END IF
         DO spin = 1, SIZE(density, 2)
            IF (PRESENT(laplacian)) laplacian(:, spin) = laplacian(:, spin) + REAL(laplace(:, 1), dp)/SIZE(density, 2)
            density(:, spin) = density(:, spin) + REAL(value(:, 1), dp)/REAL(SIZE(density, 2), dp)
            gradient(:, :, spin) = gradient(:, :, spin) + REAL(spatial(:, 1, :), dp)/REAL(SIZE(density, 2), dp)
         END DO
      END DO
      IF (.NOT. PRESENT(kinetic)) RETURN
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         reconstruct_core = ALLOCATED(state%paw_reconstruction) .AND. state%paw(ikind)%active
         IF (state%core_kinetic_cache(ikind)%nproj == 0 .AND. .NOT. reconstruct_core) CYCLE
         IF (state%paw(ikind)%active) THEN
            ASSOCIATE (core => state%paw(ikind)%xcgrid%core_kinetic)
               IF (.NOT. ALLOCATED(core%wave)) CYCLE
               radius = MERGE(core%ae_support_radius, core%support_radius, reconstruct_core)
            END ASSOCIATE
            atom_lower = lower - atoms(atom)%r
            atom_upper = upper - atoms(atom)%r
            value = CMPLX(0.0_dp, 0.0_dp, dp)
            DO image = 1, SIZE(state%core_images, 2)
               image_shift = MATMUL(cell%hmat, REAL(state%core_images(:, image), dp))
               IF (.NOT. qs_upf_inverse_augmentation_has_support(image_shift, radius, atom_lower, atom_upper)) CYCLE
               DO point = 1, np
                  displacement = state%atom_grid%points(:, point) - atoms(atom)%r - image_shift
                  IF (reconstruct_core) THEN
                     CALL paw_core_kinetic_ae_cartesian(state%paw(ikind)%xcgrid%core_kinetic, displacement, tau, tau_gradient)
                  ELSE
                     CALL paw_core_kinetic_cartesian(state%paw(ikind)%xcgrid%core_kinetic, displacement, tau, tau_gradient)
                  END IF
                  IF (PRESENT(point_response)) THEN
                     CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
                     motion = point_response(:, point) - atom_response(:, atom) - &
                              MATMUL(cell_response, REAL(state%core_images(:, image), dp))
                     tau = DOT_PRODUCT(tau_gradient, motion)
                  END IF
                  value(point, 1) = value(point, 1) + tau
               END DO
            END DO
         ELSE IF (PRESENT(point_response)) THEN
            CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
            CALL upf_radial_fields_periodic(state%core_kinetic_cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial, dv, dg, &
                                            point_response, atom_response(:, atom), cell_response)
            value(:, :) = dv
         ELSE
            CALL upf_radial_fields_periodic(state%core_kinetic_cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial)
         END IF
         DO spin = 1, SIZE(kinetic, 2)
            kinetic(:, spin) = kinetic(:, spin) + REAL(value(:, 1), dp)/REAL(SIZE(kinetic, 2), dp)
         END DO
      END DO
   END SUBROUTINE core_fields

END MODULE qs_upf_inverse_scf_xc

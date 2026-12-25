!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Inverse reconstruction identities, conditioning and analytic field/operator responses.
! **************************************************************************************************
PROGRAM upf_inverse_unittest
   USE atom_upf,                        ONLY: atom_upfpot_type
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_container_types,       ONLY: add_basis_set_to_container
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE compensated_arithmetic,          ONLY: twofold_add,&
                                              twofold_real_type,&
                                              twofold_value
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_evaluate,&
                                              gaussian_basis_fields_periodic,&
                                              gaussian_basis_workspace_type
   USE gaussian_coulomb_fields,         ONLY: gaussian_coulomb_fields_evaluate,&
                                              gaussian_coulomb_fields_evaluate_batch,&
                                              gaussian_coulomb_fields_init,&
                                              gaussian_coulomb_fields_periodic,&
                                              gaussian_coulomb_fields_prepare,&
                                              gaussian_coulomb_fields_screen,&
                                              gaussian_coulomb_fields_truncate,&
                                              gaussian_coulomb_fields_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite,&
                                              ieee_quiet_nan,&
                                              ieee_value
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi,&
                                              pi
   USE mathlib,                         ONLY: det_3x3,&
                                              invmat
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE particle_types,                  ONLY: particle_type
   USE paw_core_kinetic,                ONLY: paw_core_kinetic_ae_cartesian,&
                                              paw_core_kinetic_type,&
                                              paw_core_radial_slopes,&
                                              paw_core_radial_value
   USE paw_dataset,                     ONLY: paw_kind_init
   USE paw_onecenter,                   ONLY: paw_onecenter_hartree
   USE paw_types,                       ONLY: paw_kind_type
   USE paw_xc,                          ONLY: paw_xc_ae_core_cartesian,&
                                              paw_xc_point_adjoint,&
                                              paw_xc_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_harmonics_atom,               ONLY: harmonics_atom_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_atomic_operators,&
                                              qs_upf_inverse_atomic_overlap,&
                                              qs_upf_inverse_evaluate,&
                                              qs_upf_inverse_prepare,&
                                              qs_upf_inverse_response,&
                                              qs_upf_inverse_soft_projectors
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_inverse_atom_grid_prepare,&
                                              qs_upf_inverse_atom_grid_ref_type,&
                                              qs_upf_inverse_atom_grid_response,&
                                              qs_upf_inverse_atom_grid_type
   USE qs_upf_inverse_density,          ONLY: qs_upf_inverse_density_radial,&
                                              qs_upf_inverse_density_radial_adjoint,&
                                              qs_upf_inverse_kinetic_center,&
                                              qs_upf_inverse_kinetic_collocate,&
                                              qs_upf_inverse_kinetic_integrate,&
                                              qs_upf_inverse_kinetic_operator
   USE qs_upf_inverse_gth_local,        ONLY: qs_upf_inverse_gth_local_paw
   USE qs_upf_inverse_paw,              ONLY: qs_upf_inverse_paw_collocate,&
                                              qs_upf_inverse_paw_density_adjoint,&
                                              qs_upf_inverse_paw_density_fourier,&
                                              qs_upf_inverse_paw_local_operator,&
                                              qs_upf_inverse_paw_operator
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_type
   USE qs_uspp_types,                   ONLY: qs_uspp_type
   USE skala_orbital_constraints,       ONLY: &
        skala_constrained_stationarity, skala_constraint_chart_create, &
        skala_constraint_chart_restore, skala_constraint_chart_type, skala_cusp_admissibility, &
        skala_orbital_chart_create, skala_orbital_chart_density_response, &
        skala_orbital_chart_derivative, skala_orbital_chart_evaluate, &
        skala_orbital_chart_operator_response, skala_orbital_chart_precondition, &
        skala_orbital_chart_release, skala_orbital_chart_restrict, skala_orbital_chart_scales, &
        skala_orbital_chart_set_occupations, skala_orbital_chart_set_reference, &
        skala_orbital_chart_size, skala_orbital_chart_symmetry, skala_orbital_chart_type, &
        skala_orbital_multiplets, skala_orbital_multiplets_refine
   USE t_c_g0,                          ONLY: free_C0,&
                                              init_truncated => init
   USE upf_core,                        ONLY: upf_core_fourier,&
                                              upf_core_kinetic_fourier,&
                                              upf_core_radial_init
   USE upf_inverse,                     ONLY: &
        upf_inverse_atomic_init, upf_inverse_atomic_residual, upf_inverse_atomic_type, &
        upf_inverse_basis, upf_inverse_basis_response, upf_inverse_density_evaluate, &
        upf_inverse_fields_init, upf_inverse_init, upf_inverse_kinetic_evaluate, &
        upf_inverse_kinetic_init, upf_inverse_kinetic_matrix, upf_inverse_kinetic_type, &
        upf_inverse_operator, upf_inverse_operator_response, upf_inverse_project, &
        upf_inverse_project_adjoint, upf_inverse_project_response, upf_inverse_type
   USE upf_inverse_coulomb,             ONLY: &
        upf_inverse_coulomb_center_type, upf_inverse_coulomb_compensate, &
        upf_inverse_coulomb_compensation_adjoint, upf_inverse_coulomb_density, &
        upf_inverse_coulomb_density_adjoint, upf_inverse_coulomb_fourier_kernel, &
        upf_inverse_coulomb_map_type, upf_inverse_coulomb_pair_geometry, &
        upf_inverse_coulomb_pair_kernel, upf_inverse_coulomb_periodic, &
        upf_inverse_coulomb_potential_type, upf_inverse_coulomb_prepare, &
        upf_inverse_coulomb_radial, upf_inverse_coulomb_radial_response
   USE upf_inverse_lattice,             ONLY: &
        upf_inverse_lattice_adjoint, upf_inverse_lattice_bloch, upf_inverse_lattice_bound, &
        upf_inverse_lattice_error_bounds, upf_inverse_lattice_init, upf_inverse_lattice_project, &
        upf_inverse_lattice_residual, upf_inverse_lattice_response, &
        upf_inverse_lattice_response_residual, upf_inverse_lattice_type
   USE upf_inverse_precision,           ONLY: upf_inverse_orbital_expectation,&
                                              upf_inverse_orbital_projector_density,&
                                              upf_inverse_projector_operator
   USE upf_inverse_quadrature,          ONLY: &
        upf_inverse_cross_density, upf_inverse_density_residual, upf_inverse_pair, &
        upf_inverse_projector_density, upf_inverse_projector_pair, upf_inverse_semilocal_pair, &
        upf_inverse_semilocal_residual, upf_inverse_semilocal_response, upf_inverse_smooth_density
   USE upf_projector_integrals,         ONLY: upf_projector_angular_init,&
                                              upf_projector_init,&
                                              upf_projector_overlap,&
                                              upf_projector_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_evaluate,&
                                              upf_radial_fields_periodic,&
                                              upf_radial_fields_type
   USE upf_types,                       ONLY: upf_radial_weights,&
                                              upf_uses_model_core_tau
   USE uspp_augmentation,               ONLY: uspp_augmentation_fourier,&
                                              uspp_augmentation_init,&
                                              uspp_augmentation_prepare_fourier,&
                                              uspp_augmentation_prepare_realspace
#include "../base/base_uses.f90"

   IMPLICIT NONE
   TYPE roundoff_cusp_context
      REAL(dp) :: energy_zero = 1.e8_dp, last_coordinate = 0.0_dp
      INTEGER :: queries = 0
      LOGICAL :: interrupt = .TRUE.
   END TYPE roundoff_cusp_context
   REAL(dp), PARAMETER :: step = 1.e-5_dp
   REAL(dp), PARAMETER :: stationarity_tolerance = 1.e-8_dp
   REAL(dp) :: max_error = 0.0_dp
   INTEGER :: stop_polls = 0
   INTEGER :: analytical_hessian_calls = 0
   INTEGER :: curved_constraint_calls = 0
   INTEGER :: segment_queries = 0
   TYPE(mp_comm_type) :: comm

   CALL mp_world_init(comm)
   CALL check_inverse()
   CALL check_physical_stationarity()
   CALL check_retained_failed_constraint()
   CALL check_constrained_curvature()
   CALL check_dependent_constraints()
   CALL check_cusp_normals()
   CALL check_orbital_symmetry()
   CALL check_lattice_inverse()
   CALL check_projector_density()
   CALL check_density_residual()
   CALL check_radial_coulomb()
   CALL check_pair_coulomb()
   CALL check_periodic_coulomb()
   CALL check_cartesian_self_images()
   CALL check_atomic_background_measure()
   CALL check_periodic_atomic_quadrature()
   CALL check_center_angular()
   CALL check_fourier_coulomb()
   CALL check_core_fourier()
   CALL check_paw_core_fields()
   CALL check_paw_onecenter()
   CALL check_paw_density_fourier()
   CALL check_nc_fields()
   CALL check_kinetic_fields()
   CALL check_gaussian_fields()
   CALL mp_world_finalize()
   WRITE (*, '(A)') 'upf_inverse_unittest PASS'
CONTAINS
! **************************************************************************************************
!> \brief Count a periodic FFT background once in each physical boundary geometry.
! **************************************************************************************************
   SUBROUTINE check_atomic_background_measure()
      INTEGER                                            :: boundary, i, info, j, k, sample, side
      REAL(dp)                                           :: analytic, coordinates(3, 1), dh(3, 3), &
                                                            fractional(3), h(3, 3), motion(3, 1), &
                                                            total, value, values(-1:1)
      REAL(dp), ALLOCATABLE                              :: background_response(:), &
                                                            points_response(:, :), &
                                                            weights_response(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(qs_upf_inverse_atom_grid_ref_type)            :: refs(1)
      TYPE(qs_upf_inverse_atom_grid_type), ALLOCATABLE   :: state

      ALLOCATE (cell, grid, state)
      grid%nr = 1
      grid%ng_sphere = 1
      ALLOCATE (grid%rad(1), grid%weight(1, 1), grid%sin_pol(1), grid%cos_pol(1), grid%sin_azi(1), grid%cos_azi(1))
      grid%rad = 0.0_dp
      grid%weight = 1.0_dp
      grid%sin_pol = 0.0_dp
      grid%cos_pol = 1.0_dp
      grid%sin_azi = 0.0_dp
      grid%cos_azi = 1.0_dp
      refs(1)%grid => grid
      h = RESHAPE([7.0_dp, 0.0_dp, 0.3_dp, 0.5_dp, 8.1_dp, 0.0_dp, 0.0_dp, 0.4_dp, 9.2_dp], [3, 3])
      dh = RESHAPE([0.11_dp, 0.03_dp, 0.02_dp, 0.03_dp, -0.08_dp, 0.01_dp, 0.02_dp, 0.01_dp, 0.04_dp], [3, 3])
      dh = MATMUL(dh, h)
      motion(:, 1) = [0.13_dp, -0.07_dp, 0.05_dp]
      DO boundary = 0, 3
         cell%perd = 0
         IF (boundary > 0) cell%perd(1:boundary) = 1
         DO sample = 1, 2
            fractional = [0.1_dp, 0.9_dp, 1.1_dp]
            IF (sample == 2) fractional = [-0.5_dp, 1.5_dp, 2.0_dp]
            cell%hmat = h
            cell%h_inv = h
            CALL invmat(cell%h_inv, info)
            CPASSERT(info == 0)
            total = 0.0_dp
            DO i = -2*(1 - cell%perd(1)), 2*(1 - cell%perd(1))
               DO j = -2*(1 - cell%perd(2)), 2*(1 - cell%perd(2))
                  DO k = -2*(1 - cell%perd(3)), 2*(1 - cell%perd(3))
                     coordinates(:, 1) = MATMUL(h, fractional + REAL([i, j, k], dp))
                     CALL qs_upf_inverse_atom_grid_prepare(coordinates, cell, [1], refs, [0.1_dp], comm, state)
                     value = SUM(state%weights)
                     IF (ALLOCATED(state%background_weights)) value = SUM(state%background_weights)
                     total = total + value
                  END DO
               END DO
            END DO
            CALL comm%sum(total)
            CALL check(ABS(total - 1.0_dp), 'Auxiliary-cell partition', 5.e-14_dp)
            DO side = -1, 1
               cell%hmat = h + side*step*dh
               cell%h_inv = cell%hmat
               CALL invmat(cell%h_inv, info)
               CPASSERT(info == 0)
               coordinates(:, 1) = MATMUL(h, fractional) + side*step*motion(:, 1)
               CALL qs_upf_inverse_atom_grid_prepare(coordinates, cell, [1], refs, [0.1_dp], comm, state)
               IF (boundary < 3 .AND. .NOT. ALLOCATED(state%background_weights)) ERROR STOP 'Missing auxiliary cell measure'
               values(side) = SUM(state%weights)
               IF (ALLOCATED(state%background_weights)) values(side) = SUM(state%background_weights)
               IF (side /= 0) CYCLE
               ALLOCATE (points_response(3, SIZE(state%weights)), weights_response(SIZE(state%weights)), &
                         background_response(SIZE(state%weights)))
               CALL qs_upf_inverse_atom_grid_response(state, motion, dh, points_response, weights_response, background_response)
               analytic = SUM(background_response)
               DEALLOCATE (points_response, weights_response, background_response)
            END DO
            CALL comm%sum(values)
            CALL comm%sum(analytic)
            CALL check(ABS((values(1) - values(-1))/(2*step) - analytic), 'Atomic auxiliary-cell response', 2.e-8_dp)
         END DO
      END DO
      DEALLOCATE (grid%rad, grid%weight, grid%sin_pol, grid%cos_pol, grid%sin_azi, grid%cos_azi)
      DEALLOCATE (grid, cell)
   END SUBROUTINE check_atomic_background_measure

! **************************************************************************************************
!> \brief Preserve atomic quadrature symmetry and derivatives for orthogonal and hexagonal cells.
! **************************************************************************************************
   SUBROUTINE check_periodic_atomic_quadrature()
      REAL(dp), PARAMETER                                :: sin60 = SQRT(3.0_dp)/2.0_dp

      INTEGER                                            :: i, info, lattice, row, side
      REAL(dp)                                           :: analytic(2), coordinates(3, 2), &
                                                            dh(3, 3), h(3, 3), motion(3, 2), &
                                                            positions(3, 2), values(2, -1:1)
      REAL(dp), ALLOCATABLE                              :: points_response(:, :), &
                                                            weights_response(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(qs_upf_inverse_atom_grid_ref_type)            :: refs(1)
      TYPE(qs_upf_inverse_atom_grid_type), ALLOCATABLE   :: state

      ALLOCATE (cell, grid, state)
      cell%perd = 1
      dh = 0.0_dp
      dh(2, 2) = 0.4_dp
      positions(:, 1) = 0.0_dp
      motion = 0.0_dp
      motion(2, 2) = 1.0_dp
      grid%nr = 1
      grid%ng_sphere = 2
      ALLOCATE (grid%rad(1), grid%weight(2, 1), grid%sin_pol(2), grid%cos_pol(2), grid%sin_azi(2), grid%cos_azi(2))
      grid%rad = 3.1_dp
      grid%weight = 1.0_dp
      refs(1)%grid => grid
      DO lattice = 1, 2
         IF (lattice == 1) THEN
            h = RESHAPE([14.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 13.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 12.0_dp], [3, 3])
            positions(:, 2) = [0.3_dp, 6.5_dp, 0.0_dp]
            grid%sin_pol = 1.0_dp
            grid%cos_pol = 0.0_dp
            grid%sin_azi = [1.0_dp, -1.0_dp]
            grid%cos_azi = 0.0_dp
         ELSE
            h = RESHAPE([8.0_dp, 0.0_dp, 0.0_dp, 4.0_dp, 8.0_dp*sin60, 0.0_dp, 0.0_dp, 0.0_dp, 12.0_dp], [3, 3])
            positions(:, 2) = [0.0_dp, 0.0_dp, 3.5_dp]
            grid%sin_pol = SQRT(0.91_dp)
            grid%cos_pol = 0.3_dp
            grid%sin_azi = [1.0_dp, 0.5_dp]
            grid%cos_azi = [0.0_dp, -sin60]
         END IF
         values = 0.0_dp
         analytic = 0.0_dp
         DO side = -1, 1
            cell%hmat = h + side*step*dh
            cell%h_inv = cell%hmat
            CALL invmat(cell%h_inv, info)
            CPASSERT(info == 0)
            coordinates = positions + side*step*motion
            CALL qs_upf_inverse_atom_grid_prepare(coordinates, cell, [1, 1], refs, [6.0_dp, 6.0_dp], comm, state)
            IF (side == 0) THEN
               ALLOCATE (points_response(3, SIZE(state%weights)), weights_response(SIZE(state%weights)))
               CALL qs_upf_inverse_atom_grid_response(state, 0.0_dp*motion, 0.0_dp*dh, points_response, weights_response)
               CALL qs_upf_inverse_atom_grid_response(state, motion, dh, points_response, weights_response)
            END IF
            DO row = 1, SIZE(state%weights)
               IF (state%atoms(row) /= 1) CYCLE
               i = state%atom_rows(row)
               values(i, side) = state%weights(row)
               IF (side == 0) analytic(i) = weights_response(row)
            END DO
            IF (side == 0) DEALLOCATE (points_response, weights_response)
         END DO
         CALL comm%sum(values)
         CALL comm%sum(analytic)
         CALL check(ABS(values(1, 0) - values(2, 0)), 'Periodic atomic quadrature symmetry', 5.e-14_dp)
         CALL check(MAXVAL(ABS((values(:, 1) - values(:, -1))/(2*step) - analytic)), &
                    'Periodic atomic quadrature response', 2.e-8_dp)
      END DO
      DEALLOCATE (grid%rad, grid%weight, grid%sin_pol, grid%cos_pol, grid%sin_azi, grid%cos_azi)
      DEALLOCATE (grid, cell)
   END SUBROUTINE check_periodic_atomic_quadrature

! **************************************************************************************************
!> \brief Preserve symmetry and occupations while retaining the orbital differential and curvature.
! **************************************************************************************************
   SUBROUTINE check_orbital_symmetry()
      REAL(dp), PARAMETER :: coordinate(2) = [0.13_dp, -0.17_dp], &
         direction(2) = [0.31_dp, -0.47_dp], &
         occupation_direction(4) = [0.07_dp, -0.07_dp, -0.03_dp, 0.03_dp], &
         occupations(4) = [1.7_dp, 0.3_dp, 1.2_dp, 0.8_dp], step = 1.e-5_dp

      COMPLEX(dp) :: actions(4, 4, 12), anti(4, 4), block(2, 2), coefficients(4, 4), &
         density(4, 4), group_h(4, 4), h(4, 4), house(4), metric(4, 4), minus(4, 4), &
         mo_density(4, 4), orbital_rotation(4, 4), plus(4, 4), reference(4, 4), &
         reference_actions(4, 4, 12), response(4, 4), rotation(4, 4), roundoff_actions(4, 4, 12), &
         term(4, 4), weighted(4, 4), zero(4, 4)
      COMPLEX(dp), ALLOCATABLE                           :: gauge(:, :)
      INTEGER                                            :: a, b, copy, i, j, mode, ngroup, op, &
                                                            reflection
      INTEGER, ALLOCATABLE                               :: multiplets(:)
      LOGICAL                                            :: conjugating(12), valid
      REAL(dp) :: analytic, angle, derivative(2), df(4), dq(8), dqt(12), em, ep, expected(8), &
         f(4), g(8), gm(8), gp(8), gradient_minus(2), gradient_plus(2), gt(12), gtm(12), gtp(12), &
         hessian(2), hg(8), ht(12), phase, phases(4), physical(8), q(8), qt(12), scales(2), value
      REAL(dp), ALLOCATABLE                              :: auxiliary(:)
      TYPE(skala_orbital_chart_type)                     :: chart

      reference = 0.0_dp
      metric = 0.0_dp
      rotation = 0.0_dp
      anti = 0.0_dp
      zero = 0.0_dp
      DO i = 1, 4
         phase = 0.2_dp*i
         metric(i, i) = REAL(i, dp)
         reference(i, i) = EXP(CMPLX(0.0_dp, phase, dp))/SQRT(REAL(i, dp))
         rotation(i, i) = MERGE(1.0_dp, -1.0_dp, i <= 2)
         anti(i, i) = EXP(CMPLX(0.0_dp, 2.0_dp*phase, dp))
         DO j = 1, 4
            h(i, j) = CMPLX(0.11_dp*(i + j) + 0.03_dp*i*j, 0.07_dp*(i - j), dp)
         END DO
      END DO
      CALL skala_orbital_chart_create(reference, metric, occupations, .TRUE., chart, valid, variable_occupations=.TRUE.)
      IF (.NOT. valid) ERROR STOP 'Symmetry reference metric is not positive'
      CALL skala_orbital_chart_evaluate(chart, [(0.0_dp, i=1, skala_orbital_chart_size(chart))], coefficients)
      reference(:, 1) = -reference(:, 1)
      CALL skala_orbital_chart_set_reference(chart, reference, metric, valid)
      IF (.NOT. valid) ERROR STOP 'Changed symmetry reference metric is not positive'
      CALL skala_orbital_chart_evaluate(chart, [(0.0_dp, i=1, skala_orbital_chart_size(chart))], coefficients)
      CALL check(MAXVAL(ABS(coefficients - reference)), 'Changed orbital reference invalidates the zero cache')
      CALL skala_orbital_chart_set_reference(chart, reference, metric, valid)
      IF (.NOT. valid) ERROR STOP 'Repeated symmetry reference metric is not positive'
      CALL skala_orbital_chart_restrict(chart, [1, 1, 2, 2], .TRUE.)
      IF (skala_orbital_chart_size(chart) /= 2) ERROR STOP 'Wrong symmetry-restricted orbital dimension'
      ! Separated pair energies must not give an unbounded coordinate scale ratio.
      CALL skala_orbital_chart_precondition(chart, [-3.0_dp, -2.0_dp, 2.0_dp, 200.0_dp], 1.e-3_dp)
      CALL skala_orbital_chart_scales(chart, scales)
      IF (MAXVAL(scales)/MINVAL(scales) > SQRT(REAL(SIZE(scales), dp))*(1.0_dp + 1.e-12_dp)) THEN
         ERROR STOP 'Thermal orbital coordinate scaling is ill-conditioned'
      END IF
      CALL skala_orbital_chart_evaluate(chart, coordinate, coefficients)
      weighted = MATMUL(CONJG(TRANSPOSE(coefficients)), MATMUL(metric, coefficients))
      DO i = 1, 4
         weighted(i, i) = weighted(i, i) - 1.0_dp
      END DO
      CALL check(MAXVAL(ABS(weighted)), 'Restricted orbital metric normalization')
      weighted = coefficients
      DO i = 1, 4
         weighted(:, i) = weighted(:, i)*occupations(i)
      END DO
      density = MATMUL(weighted, CONJG(TRANSPOSE(coefficients)))
      CALL check(MAXVAL(ABS(MATMUL(rotation, MATMUL(density, rotation)) - density)), 'Unitary orbital restriction')
      CALL check(MAXVAL(ABS(MATMUL(anti, MATMUL(CONJG(density), CONJG(TRANSPOSE(anti)))) - density)), &
                 'Conjugating orbital restriction')
      CALL skala_orbital_chart_derivative(chart, h, derivative)
      CALL skala_orbital_chart_density_response(chart, direction, response, occupation_direction)
      analytic = SUM(derivative*direction)
      DO i = 1, 4
         analytic = analytic + occupation_direction(i)*REAL(DOT_PRODUCT(coefficients(:, i), &
                                                                        MATMUL(h, coefficients(:, i))), dp)
      END DO
      weighted = MATMUL(h, response)
      CALL check(ABS(SUM([(REAL(weighted(i, i), dp), i=1, 4)]) - analytic), 'Restricted density adjoint')
      CALL skala_orbital_chart_operator_response(chart, direction, h, zero, hessian, occupation_direction)
      CALL skala_orbital_chart_set_occupations(chart, occupations + step*occupation_direction)
      CALL skala_orbital_chart_evaluate(chart, coordinate + step*direction, plus)
      CALL skala_orbital_chart_derivative(chart, h, gradient_plus)
      CALL skala_orbital_chart_set_occupations(chart, occupations - step*occupation_direction)
      CALL skala_orbital_chart_evaluate(chart, coordinate - step*direction, minus)
      CALL skala_orbital_chart_derivative(chart, h, gradient_minus)
      CALL check(MAXVAL(ABS((gradient_plus - gradient_minus)/(2.0_dp*step) - hessian)), &
                 'Restricted orbital Hessian', 1.e-8_dp)
      CALL skala_orbital_chart_release(chart)
      CALL skala_orbital_chart_create(reference, metric, occupations, .TRUE., chart, valid)
      IF (.NOT. valid) ERROR STOP 'Empty symmetry reference is not positive'
      CALL skala_orbital_chart_restrict(chart, [1, 2, 3, 4], .TRUE.)
      IF (skala_orbital_chart_size(chart) /= 0) ERROR STOP 'Forbidden orbital rotations retained'
      CALL skala_orbital_chart_evaluate(chart, [REAL(dp) ::], coefficients)
      CALL check(MAXVAL(ABS(coefficients - reference)), 'Empty orbital restriction preserves reference')
      CALL skala_orbital_chart_release(chart)

      ! Two equivalent two-dimensional non-Abelian representations, with a complex gauge.
      actions = 0.0_dp
      conjugating = .FALSE.
      phases = [0.17_dp, -0.23_dp, 0.31_dp, -0.41_dp]
      DO reflection = 0, 1
         DO i = 0, 2
            angle = 2.0_dp*pi*REAL(i, dp)/3.0_dp
            block = RESHAPE(CMPLX([COS(angle), SIN(angle), -SIN(angle), COS(angle)], 0.0_dp, dp), [2, 2])
            IF (reflection == 1) block(:, 2) = -block(:, 2)
            op = 1 + i + 3*reflection
            DO copy = 0, 1
               actions(2*copy + 1:2*copy + 2, 2*copy + 1:2*copy + 2, op) = block
            END DO
         END DO
      END DO
      actions(:, :, 7:) = actions(:, :, :6)
      conjugating(7:) = .TRUE.
      DO op = 1, 12
         DO j = 1, 4
            DO i = 1, 4
               phase = phases(j) - phases(i)
               IF (conjugating(op)) phase = -phases(i) - phases(j)
               actions(i, j, op) = actions(i, j, op)*EXP(CMPLX(0.0_dp, phase, dp))
            END DO
         END DO
      END DO
      f = [2.0_dp, 2.0_dp, 0.0_dp, 0.0_dp]
      q = [(0.07_dp*SIN(REAL(i, dp)), i=1, 8)]
      dq = [(0.13_dp*COS(REAL(i, dp)), i=1, 8)]
      DO mode = 1, 2
         ngroup = 6*mode
         CALL skala_orbital_chart_create(reference, metric, f, .TRUE., chart, valid)
         IF (.NOT. valid) ERROR STOP 'Non-Abelian reference metric is not positive'
         CALL skala_orbital_chart_symmetry(chart, actions(:, :, :ngroup), conjugating(:ngroup), valid)
         IF (.NOT. valid) ERROR STOP 'Complete non-Abelian group was rejected'
         CALL skala_orbital_chart_evaluate(chart, q, coefficients)
         orbital_rotation = MATMUL(CONJG(TRANSPOSE(reference)), MATMUL(metric, coefficients))
         weighted = orbital_rotation
         DO i = 1, 4
            weighted(:, i) = f(i)*weighted(:, i)
         END DO
         mo_density = MATMUL(weighted, CONJG(TRANSPOSE(orbital_rotation)))
         DO op = 1, ngroup
            term = mo_density
            IF (conjugating(op)) term = CONJG(term)
            weighted = MATMUL(actions(:, :, op), MATMUL(term, CONJG(TRANSPOSE(actions(:, :, op)))))
            CALL check(MAXVAL(ABS(weighted - mo_density)), 'Complete non-Abelian orbital density covariance')
         END DO
         CALL skala_orbital_chart_derivative(chart, h, g)
         CALL skala_orbital_chart_density_response(chart, dq, response)
         weighted = MATMUL(h, response)
         CALL check(ABS(SUM([(REAL(weighted(i, i), dp), i=1, 4)]) - SUM(g*dq)), 'Group-projected orbital density adjoint')
         CALL skala_orbital_chart_operator_response(chart, dq, h, zero, hg)
         CALL skala_orbital_chart_derivative(chart, h, physical, physical_tangent=.TRUE.)
         term = MATMUL(CONJG(TRANSPOSE(coefficients)), MATMUL(h, coefficients))
         group_h = 0.0_dp
         DO op = 1, ngroup
            weighted = MATMUL(CONJG(TRANSPOSE(actions(:, :, op))), MATMUL(term, actions(:, :, op)))
            IF (conjugating(op)) weighted = CONJG(weighted)
            group_h = group_h + weighted/REAL(ngroup, dp)
         END DO
         j = 0
         DO b = 2, 4
            DO a = 1, b - 1
               IF (f(a) == f(b)) CYCLE
               value = 2.0_dp*(f(b) - f(a))/SQRT(f(a) + f(b))
               expected(j + 1:j + 2) = value*[REAL(group_h(a, b), dp), AIMAG(group_h(a, b))]
               j = j + 2
            END DO
         END DO
         CALL check(MAXVAL(ABS(physical - expected)), 'Complete-group weighted physical tangent covector')
         CALL skala_orbital_chart_evaluate(chart, q + step*dq, plus)
         CALL skala_orbital_chart_derivative(chart, h, gp)
         weighted = MATMUL(CONJG(TRANSPOSE(plus)), MATMUL(h, plus))
         ep = SUM([(f(i)*REAL(weighted(i, i), dp), i=1, 4)])
         CALL skala_orbital_chart_evaluate(chart, q - step*dq, minus)
         CALL skala_orbital_chart_derivative(chart, h, gm)
         weighted = MATMUL(CONJG(TRANSPOSE(minus)), MATMUL(h, minus))
         em = SUM([(f(i)*REAL(weighted(i, i), dp), i=1, 4)])
         CALL check(ABS((ep - em)/(2*step) - SUM(g*dq)), 'Complete-group finite orbital energy derivative', 1.e-9_dp)
         CALL check(MAXVAL(ABS((gp - gm)/(2*step) - hg)), 'Complete-group orbital Hessian', 1.e-8_dp)
         CALL skala_orbital_chart_release(chart)
      END DO
      CALL skala_orbital_chart_create(reference, metric, f, .TRUE., chart, valid, variable_occupations=.TRUE.)
      CALL skala_orbital_chart_symmetry(chart, actions(:, :, :6), conjugating(:6), valid)
      IF (valid) ERROR STOP 'Independent thermal variables cannot split a multidimensional representation'
      CALL skala_orbital_chart_release(chart)
      ! Thermal multiplets retain independent copies and the same mixed orbital/occupation response.
      f = [1.6_dp, 1.6_dp, 0.4_dp, 0.4_dp]
      df = [0.07_dp, 0.07_dp, -0.07_dp, -0.07_dp]
      qt = [(0.07_dp*SIN(REAL(i, dp)), i=1, 12)]
      dqt = [(0.13_dp*COS(REAL(i, dp)), i=1, 12)]
      DO mode = 1, 2
         ngroup = 6*mode
         CALL skala_orbital_chart_create(reference, metric, f, .TRUE., chart, valid, variable_occupations=.TRUE.)
         IF (.NOT. valid) ERROR STOP 'Thermal multiplet metric is not positive'
         CALL skala_orbital_chart_symmetry(chart, actions(:, :, :ngroup), conjugating(:ngroup), valid, &
                                           occupation_groups=[1, 1, 3, 3])
         IF (.NOT. valid) ERROR STOP 'Compatible thermal multiplets were rejected'
         CALL skala_orbital_chart_evaluate(chart, qt, coefficients)
         CALL skala_orbital_chart_derivative(chart, h, gt)
         CALL skala_orbital_chart_density_response(chart, dqt, response, df)
         weighted = MATMUL(CONJG(TRANSPOSE(coefficients)), MATMUL(h, coefficients))
         analytic = SUM(gt*dqt) + SUM([(df(i)*REAL(weighted(i, i), dp), i=1, 4)])
         weighted = MATMUL(h, response)
         CALL check(ABS(SUM([(REAL(weighted(i, i), dp), i=1, 4)]) - analytic), 'Thermal multiplet density adjoint')
         CALL skala_orbital_chart_operator_response(chart, dqt, h, zero, ht, df)
         CALL skala_orbital_chart_set_occupations(chart, f + step*df)
         CALL skala_orbital_chart_evaluate(chart, qt + step*dqt, plus)
         CALL skala_orbital_chart_derivative(chart, h, gtp)
         weighted = MATMUL(CONJG(TRANSPOSE(plus)), MATMUL(h, plus))
         ep = SUM([((f(i) + step*df(i))*REAL(weighted(i, i), dp), i=1, 4)])
         CALL skala_orbital_chart_set_occupations(chart, f - step*df)
         CALL skala_orbital_chart_evaluate(chart, qt - step*dqt, minus)
         CALL skala_orbital_chart_derivative(chart, h, gtm)
         weighted = MATMUL(CONJG(TRANSPOSE(minus)), MATMUL(h, minus))
         em = SUM([((f(i) - step*df(i))*REAL(weighted(i, i), dp), i=1, 4)])
         CALL check(ABS((ep - em)/(2*step) - analytic), 'Finite thermal multiplet energy derivative', 1.e-9_dp)
         CALL check(MAXVAL(ABS((gtp - gtm)/(2*step) - ht)), 'Mixed thermal multiplet Hessian', 1.e-8_dp)
         orbital_rotation = MATMUL(CONJG(TRANSPOSE(reference)), MATMUL(metric, minus))
         weighted = orbital_rotation
         DO i = 1, 4
            weighted(:, i) = (f(i) - step*df(i))*weighted(:, i)
         END DO
         mo_density = MATMUL(weighted, CONJG(TRANSPOSE(orbital_rotation)))
         DO op = 1, ngroup
            term = mo_density
            IF (conjugating(op)) term = CONJG(term)
            weighted = MATMUL(actions(:, :, op), MATMUL(term, CONJG(TRANSPOSE(actions(:, :, op)))))
            CALL check(MAXVAL(ABS(weighted - mo_density)), 'Thermal multiplet density covariance')
         END DO
         CALL skala_orbital_chart_release(chart)
      END DO
      ! Allowed roundoff in the group actions must preserve the orbital energy-zero invariance.
      reference_actions = actions
      actions(1, 3, 1) = actions(1, 3, 1) + 2.e-12_dp
      actions(3, 1, 1) = actions(3, 1, 1) + 2.e-12_dp
      CALL skala_orbital_chart_create(reference, metric, f, .TRUE., chart, valid, variable_occupations=.TRUE.)
      CALL skala_orbital_chart_symmetry(chart, actions, conjugating, valid, occupation_groups=[1, 1, 3, 3])
      IF (.NOT. valid) ERROR STOP 'Roundoff-scale group errors were rejected'
      qt = 0.0_dp
      CALL skala_orbital_chart_evaluate(chart, qt, coefficients)
      CALL skala_orbital_chart_derivative(chart, h, gt, physical_tangent=.TRUE.)
      CALL skala_orbital_chart_derivative(chart, h + 100.0_dp*metric, gtp, physical_tangent=.TRUE.)
      CALL check(MAXVAL(ABS(gtp - gt)), 'Thermal symmetry preserves potential-zero invariance')
      CALL skala_orbital_chart_release(chart)
      ! A tiny reference rotation can amplify operator roundoff in a separated empty eigenspace.
      rotation = 0.0_dp
      DO i = 1, 4
         rotation(i, i) = 1.0_dp
      END DO
      rotation(1, 4) = 1.e-8_dp
      rotation(4, 1) = -1.e-8_dp
      DO op = 1, 12
         term = rotation
         IF (conjugating(op)) term = CONJG(term)
         roundoff_actions(:, :, op) = MATMUL(CONJG(TRANSPOSE(rotation)), MATMUL(reference_actions(:, :, op), term))
      END DO
      actions = roundoff_actions
      CALL skala_orbital_multiplets(actions, conjugating, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                                    [0.1_dp, 0.1_dp, 0.1002_dp, 0.1002_dp], 4, gauge, multiplets, auxiliary, valid)
      IF (valid) ERROR STOP 'Roundoff-sensitive reference was not exercised'
      DO mode = 1, 2
         actions = roundoff_actions
         CALL skala_orbital_multiplets_refine(actions, conjugating, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                                              [0.1_dp, 0.1_dp, 0.1002_dp, 0.1002_dp] + 100.0_dp*(mode - 1), &
                                              4, gauge, multiplets, auxiliary, valid)
         IF (.NOT. valid) ERROR STOP 'Roundoff-stable thermal reference was rejected'
         weighted = MATMUL(gauge*SPREAD(auxiliary - 100.0_dp*(mode - 1), 1, 4), CONJG(TRANSPOSE(gauge)))
         weighted(1, 1) = weighted(1, 1) - 0.1_dp
         weighted(2, 2) = weighted(2, 2) - 0.1_dp
         weighted(3, 3) = weighted(3, 3) - 0.1002_dp
         weighted(4, 4) = weighted(4, 4) - 0.1002_dp
         CALL check(MAXVAL(ABS(weighted)), 'Refined original auxiliary operator and energy zero', 3.e-11_dp)
      END DO
      actions = roundoff_actions
      CALL skala_orbital_multiplets_refine(actions, conjugating, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                                           [0.1_dp, 0.1_dp, 0.1012_dp, 0.1002_dp], 4, gauge, multiplets, auxiliary, valid)
      IF (valid) ERROR STOP 'A noncovariant thermal reference was repaired'
      actions = reference_actions
      house = CMPLX([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [0.0_dp, 1.0_dp, -2.0_dp, 0.5_dp], dp)
      house = house/NORM2(ABS(house))
      rotation = -2.0_dp*SPREAD(house, 2, 4)*SPREAD(CONJG(house), 1, 4)
      DO i = 1, 4
         rotation(i, i) = rotation(i, i) + 1.0_dp
      END DO
      DO op = 1, 12
         term = rotation
         IF (conjugating(op)) term = CONJG(term)
         reference_actions(:, :, op) = MATMUL(CONJG(TRANSPOSE(rotation)), MATMUL(actions(:, :, op), term))
      END DO
      DO mode = 1, 2
         ngroup = 6*mode
         actions = reference_actions
         CALL skala_orbital_multiplets(actions(:, :, :ngroup), conjugating(:ngroup), &
                                       [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [0.1_dp, 0.1_dp, 0.1_dp, 0.1_dp], &
                                       4, gauge, multiplets, auxiliary, valid)
         IF (.NOT. valid) ERROR STOP 'Equivalent thermal multiplets were not resolved'
         IF (COUNT(multiplets == [(i, i=1, 4)]) /= 2) ERROR STOP 'Equivalent copies were coupled unnecessarily'
         IF (COUNT(multiplets == multiplets(1)) /= 2) ERROR STOP 'An irreducible multiplet was split'
         weighted = MATMUL(CONJG(TRANSPOSE(gauge)), gauge)
         DO i = 1, 4
            weighted(i, i) = weighted(i, i) - 1.0_dp
         END DO
         CALL check(MAXVAL(ABS(weighted)), 'Thermal multiplet gauge unitarity')
         CALL check(MAXVAL(ABS(auxiliary - 0.1_dp)), 'Thermal multiplet reference energies preserved')
         DO op = 1, ngroup
            CALL check(MAXVAL(PACK(ABS(actions(:, :, op)), &
                                   SPREAD(multiplets, 2, 4) /= SPREAD(multiplets, 1, 4))), &
                       'Thermal reference actions close within each multiplet')
         END DO
      END DO
      actions = reference_actions
      CALL skala_orbital_multiplets(actions, conjugating, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                                    [0.1_dp, 0.1_dp, 0.1_dp, 0.1_dp], 3, gauge, multiplets, auxiliary, valid)
      IF (valid) ERROR STOP 'Incomplete retained multiplet was accepted'
      actions = reference_actions
      CALL skala_orbital_multiplets(actions, conjugating, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
                                    [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], 0, gauge, multiplets, auxiliary, valid)
      IF (.NOT. valid) ERROR STOP 'Invariant empty completion was rejected'
      DO i = 1, 4
         gauge(i, i) = gauge(i, i) - 1.0_dp
      END DO
      CALL check(MAXVAL(ABS(gauge)), 'Empty completion retains its original gauge')
      CALL skala_orbital_chart_create(reference, metric, occupations, .TRUE., chart, valid)
      CALL skala_orbital_chart_symmetry(chart, actions(:, :, :6), conjugating(:6), valid)
      IF (valid) ERROR STOP 'Noncovariant initial occupations were silently changed'
      CALL skala_orbital_chart_release(chart)
   END SUBROUTINE check_orbital_symmetry

! **************************************************************************************************
!> \brief Resolve an anisotropic quadratic on a curved constraint below the energy resolution.
! **************************************************************************************************
   SUBROUTINE check_constrained_curvature()
      REAL(dp), PARAMETER :: tolerance = 1.e-11_dp, weights(3) = [1.0_dp, 0.01_dp, 0.0001_dp]

      INTEGER                                            :: i, iterations, method
      LOGICAL                                            :: converged, valid
      REAL(dp) :: anisotropic(9), coordinate(4), derivative(9), empty(0), energy, energy_zero, &
         implicit_derivative, jacobian(1, 4), midpoint(4), negative(2), seed(4), values(1)
      TYPE(skala_constraint_chart_type)                  :: curve

      coordinate(:3) = [0.01_dp, 0.02_dp, 0.03_dp]
      coordinate(4) = SUM(coordinate(:3)**2)
      energy_zero = 1.e8_dp
      CALL skala_constraint_chart_create(curved_constraints, energy_zero, coordinate, [1.e-16_dp], curve, valid)
      IF (.NOT. valid) ERROR STOP 'Could not define the physical constraint curve'
      ! The midpoint of two feasible orbital-coordinate endpoints is not generally feasible.
      midpoint(:3) = 1.5_dp*coordinate(:3)
      midpoint(4) = 2.5_dp*coordinate(4)
      IF (ABS(midpoint(4) - SUM(midpoint(:3)**2)) < 1.e-5_dp) THEN
         ERROR STOP 'Linear interpolation did not distinguish the curved physical surface'
      END IF
      CALL skala_constraint_chart_restore(curve, curved_constraints, energy_zero, midpoint, values, jacobian, valid)
      IF (.NOT. valid .OR. ABS(values(1)) > 1.e-16_dp) ERROR STOP 'Constraint curve lost physical feasibility'
      IF (ANY(midpoint(:3) /= 1.5_dp*coordinate(:3))) ERROR STOP 'Constraint restoration changed free coordinates'
      IF (ABS(midpoint(4) - SUM(midpoint(:3)**2)) > 1.e-16_dp) ERROR STOP 'Wrong restored physical curve'
      midpoint(:3) = [0.0625_dp, 0.03125_dp, 0.015625_dp]
      seed(4) = SUM(midpoint(:3)**2)
      seed(:3) = coordinate(:3)
      midpoint(4) = 0.0_dp
      curved_constraint_calls = 0
      CALL skala_constraint_chart_restore(curve, curved_constraints, energy_zero, midpoint, values, jacobian, valid, &
                                          dependent_seed=seed)
      IF (.NOT. valid .OR. curved_constraint_calls /= 1) ERROR STOP 'Exact dependent seed required extra restoration'
      IF (ANY(midpoint(:3) /= [0.0625_dp, 0.03125_dp, 0.015625_dp])) ERROR STOP 'Dependent seed changed free coordinates'
      CALL skala_constrained_stationarity(curved_constraints, curved_energy_gradient, energy_zero, coordinate, &
                                          [1.e-16_dp], tolerance, converged, max_iterations=4, iterations=iterations)
      IF (.NOT. converged .OR. iterations > 4 .OR. NORM2(weights*coordinate(:3)) > tolerance) THEN
         ERROR STOP 'Implicit constrained curvature was not resolved below energy resolution'
      END IF
      IF (ABS(coordinate(4) - SUM(coordinate(:3)**2)) > 1.e-16_dp) THEN
         ERROR STOP 'Reduced-gradient curvature changed the physical constraint'
      END IF
      ! The analytical reduction must retain the curved normal and original field units.
      coordinate(:3) = [0.01_dp, 0.02_dp, 0.03_dp]
      coordinate(4) = SUM(coordinate(:3)**2)
      analytical_hessian_calls = 0
      CALL skala_constrained_stationarity(scaled_curved_constraints, curved_energy_gradient, energy_zero, coordinate, &
                                          [1.e-24_dp], tolerance, converged, max_iterations=4, iterations=iterations, &
                                          curvature_steps=.TRUE., apply_lagrangian_hessian=curved_lagrangian_hessian)
      IF (.NOT. converged .OR. iterations > 4 .OR. NORM2(weights*coordinate(:3)) > tolerance) THEN
         ERROR STOP 'Analytical Lagrangian curvature did not reach the original minimum'
      END IF
      IF (ABS(coordinate(4) - SUM(coordinate(:3)**2)) > 1.e-16_dp .OR. analytical_hessian_calls == 0) THEN
         ERROR STOP 'Analytical constrained response lost feasibility or was not used'
      END IF
      ! An unresolved BFGS decrease leaves one free direction above tolerance.
      coordinate(:3) = [1.e-6_dp, 2.e-6_dp, 0.0_dp]
      coordinate(4) = SUM(coordinate(:3)**2)
      CALL skala_constrained_stationarity(scaled_curved_constraints, curved_energy_gradient, energy_zero, coordinate, &
                                          [1.e-24_dp], tolerance, converged, max_iterations=1, iterations=iterations, &
                                          curvature_steps=.TRUE., apply_lagrangian_hessian=curved_lagrangian_hessian, &
                                          check_stalled_segment=crossing_segment)
      IF (.NOT. converged .OR. iterations /= 1 .OR. NORM2(weights*coordinate(:3)) > tolerance) THEN
         ERROR STOP 'Analytical constrained curvature missed the final step below energy resolution'
      END IF
      ! Feasibility in field units alone does not resolve a weak-normal orbital curve.
      coordinate = [0.2_dp, 0.0_dp, 0.0_dp, 0.04_dp + 1.e-10_dp]
      CALL skala_constraint_chart_create(scaled_curved_constraints, energy_zero, coordinate, [1.e-17_dp], curve, valid)
      IF (.NOT. valid) ERROR STOP 'Could not define the scaled physical constraint curve'
      CALL skala_constraint_chart_restore(curve, scaled_curved_constraints, energy_zero, coordinate, values, jacobian, valid)
      IF (.NOT. valid .OR. ABS(values(1)) > 1.e-17_dp) ERROR STOP 'Scaled constraint lost physical feasibility'
      ! E=1e4*(h**2-|u|**4)+|u|**2/2 has reduced derivative u on h=|u|**2.
      implicit_derivative = coordinate(1) + 4.e4_dp*coordinate(1)*(coordinate(4) - SUM(coordinate(:3)**2))
      IF (ABS(implicit_derivative - coordinate(1)) > 1.e-11_dp) THEN
         ERROR STOP 'Feasible field windows did not resolve implicit-curve derivatives'
      END IF
      ! Exercise both the existing differences and the supplied exact curvature.
      DO method = 1, 2
      DO i = 1, SIZE(anisotropic)
         anisotropic(i) = 0.3_dp*COS(1.7_dp*REAL(i, dp))
      END DO
      energy_zero = 0.0_dp
      IF (method == 1) THEN
         CALL skala_constrained_stationarity(empty_constraints, anisotropic_energy_gradient, energy_zero, &
                                             anisotropic, empty, tolerance, converged, max_iterations=200, iterations=iterations)
      ELSE
         analytical_hessian_calls = 0
         CALL skala_constrained_stationarity(empty_constraints, anisotropic_energy_gradient, energy_zero, &
                                             anisotropic, empty, tolerance, converged, max_iterations=200, iterations=iterations, &
                                             curvature_steps=.TRUE., apply_hessian=anisotropic_hessian)
         IF (analytical_hessian_calls == 0) ERROR STOP 'Supplied analytical Hessian was not used'
      END IF
      CALL anisotropic_energy_gradient(anisotropic, energy, derivative, energy_zero)
      IF (.NOT. converged .OR. iterations > 200 .OR. NORM2(derivative) > tolerance .OR. NORM2(anisotropic) > 1.e-7_dp) THEN
         ERROR STOP 'Anisotropic curvature did not reach the original gradient tolerance'
      END IF
      END DO
      ! Below the energy resolution, modest gradient progress can waste the final step.
      energy_zero = 1.e8_dp
      DO i = 1, SIZE(anisotropic)
         anisotropic(i) = 1.e-6_dp*COS(3.0_dp*pi*(REAL(i, dp) - 0.5_dp)/REAL(SIZE(anisotropic), dp))
      END DO
      CALL skala_constrained_stationarity(empty_constraints, anisotropic_energy_gradient, energy_zero, &
                                          anisotropic, empty, tolerance, converged, max_iterations=1, iterations=iterations, &
                                          curvature_steps=.TRUE., apply_hessian=anisotropic_hessian, &
                                          check_stalled_segment=crossing_segment)
      IF (.NOT. converged .OR. iterations /= 1) ERROR STOP 'Curvature missed the final step below energy resolution'
      ! A stiff stable direction must not hide descent along negative curvature.
      negative = [0.001_dp, 0.05_dp]
      CALL skala_constrained_stationarity(empty_constraints, negative_curvature_energy_gradient, energy_zero, &
                                          negative, empty, tolerance, converged, max_iterations=1, max_step=0.1_dp, &
                                          retain_progress=.TRUE., curvature_steps=.TRUE., apply_hessian=negative_curvature_hessian)
      CALL negative_curvature_energy_gradient(negative, energy, derivative(:2), energy_zero)
      IF (energy >= -0.005_dp) ERROR STOP 'Negative curvature did not supply a resolved downhill step'
      IF (NORM2(negative - [0.001_dp, 0.05_dp]) > 0.1_dp*(1.0_dp + 128.0_dp*EPSILON(1.0_dp))) THEN
         ERROR STOP 'Negative-curvature step exceeded the original step bound'
      END IF
      ! Small resolved energy decreases in the concave region do not reduce the gradient.
      negative = [0.0_dp, 0.02_dp]
      energy_zero = 0.01_dp
      CALL skala_constrained_stationarity(empty_constraints, negative_curvature_energy_gradient, energy_zero, &
                                          negative, empty, tolerance, converged, max_iterations=80, &
                                          check_stalled_segment=crossing_segment, precondition=scaled_inverse_curvature)
      IF (.NOT. converged .OR. NORM2(negative - [0.0_dp, 1.0_dp]) > tolerance) THEN
         ERROR STOP 'Resolved downhill steps suppressed curvature recovery after gradient stagnation'
      END IF
   END SUBROUTINE check_constrained_curvature

! **************************************************************************************************
!> \brief Smooth bounded double well coupled to a stiff positive direction.
!> \param coordinate Two real coordinates.
!> \param energy Original quartic energy.
!> \param gradient Exact gradient.
!> \param context Unused caller state.
! **************************************************************************************************
   SUBROUTINE negative_curvature_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      energy = 50.0_dp*coordinate(1)**2 - 0.5_dp*coordinate(2)**2 + 0.25_dp*coordinate(2)**4
      gradient = [100.0_dp*coordinate(1), coordinate(2)**3 - coordinate(2)]
   END SUBROUTINE negative_curvature_energy_gradient

! **************************************************************************************************
!> \brief Exact second derivative of the same double well.
!> \param coordinate Original coordinates.
!> \param direction Same-coordinate tangent.
!> \param context Unused caller state.
!> \param PRODUCT Original Hessian applied to the tangent.
!> \param available Complete analytical response is supplied.
! **************************************************************************************************
   SUBROUTINE negative_curvature_hessian(coordinate, direction, context, PRODUCT, available)
      REAL(dp), INTENT(IN)                               :: coordinate(:), direction(:)
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(OUT)                              :: PRODUCT(:)
      LOGICAL, INTENT(OUT)                               :: available

      PRODUCT = [100.0_dp*direction(1), (3.0_dp*coordinate(2)**2 - 1.0_dp)*direction(2)]
      available = .TRUE.
   END SUBROUTINE negative_curvature_hessian

! **************************************************************************************************
!> \brief Positive quadratic with rotated axes, eigenvalues 1e-3 through 1e3 and exact minimum zero.
!> \param coordinate Trial coordinates.
!> \param energy Original quadratic energy, including its independent zero.
!> \param gradient Exact analytical gradient.
!> \param context Additive energy zero.
! **************************************************************************************************
   SUBROUTINE anisotropic_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      INTEGER                                            :: i, j, n
      REAL(dp) :: matrix(SIZE(coordinate), SIZE(coordinate)), eigenvalues(SIZE(coordinate)), &
         axes(SIZE(coordinate), SIZE(coordinate))

      n = SIZE(coordinate)
      DO j = 1, n
         eigenvalues(j) = 10.0_dp**(-3.0_dp + 6.0_dp*REAL(j - 1, dp)/REAL(n - 1, dp))
         DO i = 1, n
            axes(i, j) = SQRT(2.0_dp/REAL(n, dp))*COS(pi*(REAL(i, dp) - 0.5_dp)*REAL(j - 1, dp)/REAL(n, dp))
         END DO
      END DO
      axes(:, 1) = axes(:, 1)/SQRT(2.0_dp)
      matrix = MATMUL(axes*SPREAD(eigenvalues, 1, n), TRANSPOSE(axes))
      gradient = MATMUL(matrix, coordinate)
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         energy = context + 0.5_dp*DOT_PRODUCT(coordinate, gradient)
      CLASS DEFAULT
         ERROR STOP 'Invalid anisotropic quadratic context'
      END SELECT
   END SUBROUTINE anisotropic_energy_gradient

! **************************************************************************************************
!> \brief Supply the exact response of the existing rotated-quadratic control.
!> \param coordinate Original trial coordinates.
!> \param direction Hessian direction.
!> \param context Unchanged additive energy zero.
!> \param PRODUCT Exact response.
!> \param available Complete response is supplied.
! **************************************************************************************************
   SUBROUTINE anisotropic_hessian(coordinate, direction, context, PRODUCT, available)
      REAL(dp), INTENT(IN)                               :: coordinate(:), direction(:)
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(OUT)                              :: PRODUCT(:)
      LOGICAL, INTENT(OUT)                               :: available

      REAL(dp)                                           :: energy

      IF (SIZE(coordinate) /= SIZE(direction)) ERROR STOP 'Wrong analytical Hessian direction'
      CALL anisotropic_energy_gradient(direction, energy, PRODUCT, context)
      analytical_hessian_calls = analytical_hessian_calls + 1
      available = .TRUE.
   END SUBROUTINE anisotropic_hessian

! **************************************************************************************************
!> \brief A curved surface h=sum(u**2), with u the first three coordinates.
!> \param coordinate Complete trial coordinates (u,h).
!> \param values Original constraint residual.
!> \param jacobian Derivative of the residual.
!> \param context Additive energy zero of the same analytical problem.
! **************************************************************************************************
   SUBROUTINE curved_constraints(coordinate, values, jacobian, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: values(:), jacobian(:, :)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         curved_constraint_calls = curved_constraint_calls + 1
         values(1) = coordinate(4) - SUM(coordinate(:3)**2)
         jacobian(1, :3) = -2.0_dp*coordinate(:3)
         jacobian(1, 4) = 1.0_dp
      CLASS DEFAULT
         ERROR STOP 'Invalid curved-constraint context'
      END SELECT
   END SUBROUTINE curved_constraints

! **************************************************************************************************
!> \brief The same physical curve expressed in small field units.
!> \param coordinate Complete trial coordinates (u,h).
!> \param values Scaled physical residual.
!> \param jacobian Scaled physical Jacobian.
!> \param context Additive energy zero of the same analytical problem.
! **************************************************************************************************
   SUBROUTINE scaled_curved_constraints(coordinate, values, jacobian, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: values(:), jacobian(:, :)
      CLASS(*), INTENT(INOUT)                            :: context

      CALL curved_constraints(coordinate, values, jacobian, context)
      values = 1.e-8_dp*values
      jacobian = 1.e-8_dp*jacobian
   END SUBROUTINE scaled_curved_constraints

! **************************************************************************************************
!> \brief A reduced quadratic with a nonzero normal derivative and an independent energy zero.
!> \param coordinate Complete trial coordinates (u,h).
!> \param energy E0+sum(weights*u**2)/2+normal*(h-sum(u**2)).
!> \param gradient Complete energy derivative before eliminating h.
!> \param context Additive energy zero E0.
! **************************************************************************************************
   SUBROUTINE curved_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      REAL(dp), PARAMETER :: normal = 0.25_dp, weights(3) = [1.0_dp, 0.01_dp, 0.0001_dp]

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         energy = context + 0.5_dp*SUM(weights*coordinate(:3)**2) &
                  + normal*(coordinate(4) - SUM(coordinate(:3)**2))
         gradient(:3) = weights*coordinate(:3) - 2.0_dp*normal*coordinate(:3)
         gradient(4) = normal
      CLASS DEFAULT
         ERROR STOP 'Invalid curved-energy context'
      END SELECT
   END SUBROUTINE curved_energy_gradient

! **************************************************************************************************
!> \brief Exact Lagrangian Hessian for the existing curved quadratic in small field units.
!> \param coordinate Original coordinates (u,h).
!> \param direction Full tangent direction.
!> \param multipliers Original-unit coefficient of 1e-8*(h-|u|**2).
!> \param context Additive energy zero.
!> \param PRODUCT Complete Lagrangian Hessian product.
!> \param available Whether this exact response is supplied.
! **************************************************************************************************
   SUBROUTINE curved_lagrangian_hessian(coordinate, direction, multipliers, context, PRODUCT, available)
      REAL(dp), INTENT(IN)                               :: coordinate(:), direction(:), &
                                                            multipliers(:)
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(OUT)                              :: PRODUCT(:)
      LOGICAL, INTENT(OUT)                               :: available

      REAL(dp), PARAMETER :: weights(3) = [1.0_dp, 0.01_dp, 0.0001_dp]

      IF (SIZE(coordinate) /= 4 .OR. SIZE(direction) /= 4 .OR. SIZE(multipliers) /= 1) THEN
         ERROR STOP 'Invalid curved Lagrangian response dimensions'
      END IF
      IF (ABS(direction(4) - 2.0_dp*DOT_PRODUCT(coordinate(:3), direction(:3))) > &
          128.0_dp*EPSILON(0.0_dp)*NORM2(direction)) ERROR STOP 'Lagrangian direction left the original tangent'
      IF (ABS(1.e-8_dp*multipliers(1) - 0.25_dp) > 128.0_dp*EPSILON(0.0_dp)) THEN
         ERROR STOP 'Lagrangian multiplier lost its original field units'
      END IF
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         available = .TRUE.
      CLASS DEFAULT
         ERROR STOP 'Invalid curved Lagrangian response context'
      END SELECT
      PRODUCT(:3) = (weights - 0.5_dp + 2.e-8_dp*multipliers(1))*direction(:3)
      PRODUCT(4) = 0.0_dp
      analytical_hessian_calls = analytical_hessian_calls + 1
   END SUBROUTINE curved_lagrangian_hessian

! **************************************************************************************************
!> \brief Retain every physical residual when several samples share an independent condition.
! **************************************************************************************************
   SUBROUTINE check_dependent_constraints()
      REAL(dp), PARAMETER :: initial(2) = [0.2_dp, -0.1_dp], &
         tolerances(4) = [1.e-30_dp, 2.0_dp, 3.e-12_dp, 1.e-12_dp]

      INTEGER                                            :: case_index, problem
      LOGICAL                                            :: converged
      REAL(dp)                                           :: coordinate(2), jacobian(4, 2), values(4)

      DO case_index = 0, 2
         problem = case_index
         coordinate = initial
         CALL skala_constrained_stationarity(dependent_constraints, dependent_energy_gradient, problem, coordinate, &
                                             tolerances, stationarity_tolerance, converged, max_iterations=40)
         IF (problem == 0) THEN
            CALL dependent_constraints(coordinate, values, jacobian, problem)
            IF (.NOT. converged .OR. ANY(ABS(values) > tolerances)) THEN
               ERROR STOP 'Redundant physical samples lost their original feasibility checks'
            END IF
            IF (NORM2(coordinate - [1.0_dp, -1.0_dp]) > stationarity_tolerance) THEN
               ERROR STOP 'Rank reduction changed the constrained stationary point'
            END IF
         ELSE IF (converged .OR. ANY(coordinate /= initial)) THEN
            ERROR STOP 'An incompatible dependent or zero-normal constraint was discarded'
         END IF
      END DO
   END SUBROUTINE check_dependent_constraints

! **************************************************************************************************
!> \brief Supply three proportional samples with different units and a constant fourth sample.
!> \param coordinate Two independent orbital coordinates.
!> \param values All four original physical residuals.
!> \param jacobian Derivative of each residual.
!> \param context Zero for compatible samples, one or two for incompatible dependent or constant data.
! **************************************************************************************************
   SUBROUTINE dependent_constraints(coordinate, values, jacobian, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: values(:), jacobian(:, :)
      CLASS(*), INTENT(INOUT)                            :: context

      REAL(dp), PARAMETER :: factors(4) = [1.e-18_dp, 2.e12_dp, -3.0_dp, 0.0_dp]

      values(:) = factors*SUM(coordinate)
      jacobian(:, :) = SPREAD(factors, 2, SIZE(coordinate))
      SELECT TYPE (context)
      TYPE IS (INTEGER)
         IF (context == 1) values(2) = values(2) + 20.0_dp
         IF (context == 2) values(4) = 1.e-11_dp
      CLASS DEFAULT
         ERROR STOP 'Invalid dependent-constraint control'
      END SELECT
   END SUBROUTINE dependent_constraints

! **************************************************************************************************
!> \brief A quadratic with free minimum (2,0) and constrained minimum (1,-1).
!> \param coordinate Complete trial coordinates.
!> \param energy Complete energy.
!> \param gradient Energy derivative in the same coordinates.
!> \param context The same physical-residual control used by dependent_constraints.
! **************************************************************************************************
   SUBROUTINE dependent_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (INTEGER)
         IF (context < 0 .OR. context > 2) ERROR STOP 'Invalid dependent-constraint energy control'
      CLASS DEFAULT
         ERROR STOP 'Invalid dependent-constraint energy context'
      END SELECT
      gradient(:) = coordinate - [2.0_dp, 0.0_dp]
      energy = 0.5_dp*SUM(gradient**2)
   END SUBROUTINE dependent_energy_gradient

! **************************************************************************************************
!> \brief Retain coincident physical samples and reject unattainable independent branch choices.
! **************************************************************************************************
   SUBROUTINE check_cusp_normals()
      INTEGER                                            :: dependent_sides(3), groups(2), sides(2)
      LOGICAL                                            :: admissible(2), dependent_admissible(3), &
                                                            valid
      REAL(dp) :: changes(1, 2), coupled_changes(2, 2), coupled_jacobian(2, 2), &
         dependent_changes(2, 3), dependent_jacobian(3, 2), jacobian(2, 1)

      jacobian(:, 1) = [2.e-18_dp, 4.e12_dp]
      changes(1, :) = [-1.0_dp, -4.0_dp]
      CALL skala_cusp_admissibility([3.0_dp], changes, jacobian, admissible, sides, valid)
      IF (.NOT. valid .OR. .NOT. ALL(admissible) .OR. ANY(sides /= 0)) THEN
         ERROR STOP 'Coincident density normals were discarded or affected by their physical units'
      END IF
      jacobian(:, 1) = [1.0_dp, -1.0_dp]
      changes(1, :) = [-4.0_dp, 2.0_dp]
      CALL skala_cusp_admissibility([3.0_dp], changes, jacobian, admissible, sides, valid)
      IF (.NOT. valid .OR. .NOT. ALL(admissible)) ERROR STOP 'Opposite density normals did not switch together'
      ! Independent weights can cancel -1.5 + 2*lambda_1 + 2*lambda_2. Both attainable
      ! physical sides have slope +0.5, requiring negative-side descent of the first sample.
      changes = 2.0_dp
      CALL skala_cusp_admissibility([-1.5_dp], changes, jacobian, admissible, sides, valid)
      IF (.NOT. valid .OR. ANY(admissible) .OR. ANY(sides /= [-1, 1])) THEN
         ERROR STOP 'An unattainable convex cancellation was accepted as a physical minimum'
      END IF
      jacobian(:, 1) = [1.0_dp, 2.0_dp]
      changes(1, :) = [1.0_dp, 1.0_dp]
      CALL skala_cusp_admissibility([-1.0_dp], changes, jacobian, admissible, sides, valid)
      IF (.NOT. valid .OR. ANY(admissible) .OR. ANY(sides /= 1)) ERROR STOP 'A concave coincident cusp was accepted'
      ! Dual normals of x and x+y preserve the other sample. The first cusp brackets
      ! zero, while the second admits positive-side descent without releasing the first.
      coupled_jacobian(1, :) = [1.0_dp, 0.0_dp]
      coupled_jacobian(2, :) = [1.0_dp, 1.0_dp]
      coupled_changes(:, 1) = [-2.0_dp, 0.0_dp]
      coupled_changes(:, 2) = [0.0_dp, -1.0_dp]
      CALL skala_cusp_admissibility([-1.0_dp, -2.0_dp], coupled_changes, coupled_jacobian, &
                                    admissible, sides, valid, group_ids=groups)
      IF (.NOT. valid .OR. .NOT. admissible(1) .OR. admissible(2) .OR. &
          ANY(sides /= [0, 1]) .OR. ANY(groups /= [1, 2])) THEN
         ERROR STOP 'A coupled normal release changed an admissible independent sample'
      END IF
      dependent_jacobian(:, 1) = [1.0_dp, 0.0_dp, 1.0_dp]
      dependent_jacobian(:, 2) = [0.0_dp, 1.0_dp, 1.0_dp]
      dependent_changes = 0.0_dp
      CALL skala_cusp_admissibility([0.0_dp, 0.0_dp], dependent_changes, dependent_jacobian, &
                                    dependent_admissible, dependent_sides, valid)
      IF (valid .OR. ANY(dependent_admissible) .OR. ANY(dependent_sides /= 0)) THEN
         ERROR STOP 'Coupled dependent normals were declared independent'
      END IF
   END SUBROUTINE check_cusp_normals

! **************************************************************************************************
!> \brief A scaled physical coordinate must satisfy its own gradient bound and iteration budget.
! **************************************************************************************************
   SUBROUTINE check_physical_stationarity()
      INTEGER                                            :: iterations
      LOGICAL                                            :: converged, interrupted, stopped
      REAL(dp)                                           :: coordinate(1), cusp_coordinate(2), &
                                                            empty(0), pair(2), ridge(4), scale
      TYPE(roundoff_cusp_context)                        :: cusp

      scale = 20.0_dp
      coordinate = 1.e-6_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=8, iterations=iterations)
      IF (.NOT. converged .OR. iterations /= 0) ERROR STOP 'Initial coordinate derivative should satisfy its bound'
      IF (NORM2(coordinate)/scale <= stationarity_tolerance) ERROR STOP 'Physical gradient control is not distinct'
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          verify_stationarity=scaled_physical_gradient, iterations=iterations)
      IF (converged .OR. iterations /= 1 .OR. coordinate(1) /= 1.e-6_dp) THEN
         ERROR STOP 'Physical stationarity exceeded its budget or changed a failed trial'
      END IF
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          verify_stationarity=scaled_physical_gradient, iterations=iterations, &
                                          precondition=scaled_inverse_curvature)
      IF (.NOT. converged .OR. iterations /= 1 .OR. ABS(coordinate(1)) > 1.e-12_dp) THEN
         ERROR STOP 'BFGS preconditioning without a Hessian did not establish the physical minimum'
      END IF
      coordinate = 1.0_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          verify_stationarity=scaled_physical_gradient, iterations=iterations, &
                                          retain_progress=.TRUE.)
      IF (converged .OR. iterations /= 1) ERROR STOP 'Retained progress was confused with convergence'
      IF (ABS(coordinate(1) - (1.0_dp - 1.0_dp/scale**2)) > 1.e-14_dp) THEN
         ERROR STOP 'An incomplete minimization discarded its accepted state'
      END IF
      coordinate = 1.0_dp
      stop_polls = 0
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=32, &
                                          verify_stationarity=scaled_physical_gradient, iterations=iterations, &
                                          check_stop=stop_after_first_step, stopped=stopped)
      IF (converged .OR. .NOT. stopped .OR. iterations /= 1) ERROR STOP 'Requested stop was lost'
      IF (ABS(coordinate(1) - (1.0_dp - 1.0_dp/scale**2)) > 1.e-14_dp) THEN
         ERROR STOP 'Requested stop discarded the accepted state'
      END IF
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=32, &
                                          verify_stationarity=scaled_physical_gradient, stopped=stopped)
      IF (.NOT. converged .OR. stopped .OR. ABS(coordinate(1)) > 1.e-12_dp) THEN
         ERROR STOP 'Could not resume a stopped orbital minimization'
      END IF
      coordinate = 1.0_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=32, &
                                          verify_stationarity=scaled_physical_gradient, iterations=iterations, &
                                          check_segment=crossing_segment, interrupted=interrupted, stopped=stopped)
      IF (converged .OR. stopped .OR. .NOT. interrupted .OR. iterations /= 2) THEN
         ERROR STOP 'A crossing event was confused with convergence or an external stop'
      END IF
      IF (ABS(coordinate(1) - (1.0_dp - 1.0_dp/scale**2)) > 1.e-14_dp) THEN
         ERROR STOP 'A crossing event lost the last accepted feasible state'
      END IF
      scale = 1.0_dp
      coordinate = 0.0_dp
      CALL skala_constrained_stationarity(empty_constraints, absolute_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=4, &
                                          iterations=iterations, interrupted=interrupted, &
                                          curvature_steps=.TRUE., check_stalled_segment=stalled_cusp_segment)
      IF (converged .OR. .NOT. interrupted .OR. iterations /= 1 .OR. coordinate(1) /= 0.0_dp) THEN
         ERROR STOP 'A nonsmooth minimum lost the original rejected trial or was declared differentiably stationary'
      END IF
      ! Detect the first directional reversal across a tilted cusp while its shallow
      ! tangential energy decrease is still resolved, before the smooth search stalls.
      scale = 1.e-3_dp
      cusp_coordinate = [0.7_dp, 0.5_dp]
      CALL skala_constrained_stationarity(empty_constraints, absolute_energy_gradient, scale, cusp_coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=4, &
                                          iterations=iterations, interrupted=interrupted, &
                                          check_stalled_segment=crossing_segment)
      IF (converged .OR. .NOT. interrupted) THEN
         ERROR STOP 'A persistent cusp derivative exhausted the smooth search before boundary detection'
      END IF
      cusp_coordinate = [0.7_dp, 0.5_dp]
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, absolute_energy_gradient, scale, cusp_coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=4, &
                                          iterations=iterations, interrupted=interrupted, &
                                          check_stalled_segment=crossing_segment, check_reversal_segment=bracketed_cusp_segment)
      IF (converged .OR. .NOT. interrupted .OR. segment_queries /= -1) THEN
         ERROR STOP 'The shortened derivative bracket lost a persistent cusp'
      END IF
      ! An uphill first trial can still bracket a downhill cusp before the Newton solve.
      cusp_coordinate = [0.7_dp, 0.23_dp]
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, absolute_energy_gradient, scale, cusp_coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, interrupted=interrupted, curvature_steps=.TRUE., &
                                          check_stalled_segment=crossing_segment, check_reversal_segment=bracketed_cusp_segment)
      IF (converged .OR. .NOT. interrupted .OR. iterations /= 1 .OR. segment_queries /= -1 .OR. &
          ANY(cusp_coordinate /= [0.7_dp, 0.23_dp])) THEN
         ERROR STOP 'A rejected trial bypassed the shortened physical bracket'
      END IF
      ! A smooth descent satisfying strong curvature does not require a boundary scan.
      scale = 0.5_dp
      coordinate = 0.08_dp
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, retain_progress=.TRUE., &
                                          check_stalled_segment=crossing_segment)
      IF (converged .OR. iterations /= 1 .OR. segment_queries /= 0 .OR. ABS(coordinate(1) + 0.02_dp) > 1.e-14_dp) THEN
         ERROR STOP 'A resolved smooth reversal was confused with a physical boundary'
      END IF
      coordinate = 0.052_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, check_stalled_segment=crossing_segment)
      IF (.NOT. converged .OR. iterations /= 1 .OR. segment_queries /= 0 .OR. ABS(coordinate(1)) > 1.e-14_dp) THEN
         ERROR STOP 'A smooth overshoot did not use the stationary point inside the slope bracket'
      END IF
      ! Eight steps with a constant slope trigger curvature recovery at an uphill trial.
      cusp_coordinate = [1.0_dp, 0.0_dp]
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, uphill_trial_gradient, scale, cusp_coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=9, &
                                          iterations=iterations, retain_progress=.TRUE., &
                                          check_stalled_segment=crossing_segment, check_reversal_segment=bracketed_cusp_segment)
      IF (converged .OR. iterations /= 9 .OR. segment_queries /= 0 .OR. &
          ABS(cusp_coordinate(1) - 0.175_dp) > 1.e-12_dp .OR. cusp_coordinate(2) /= 0.0_dp) THEN
         ERROR STOP 'A rejected uphill trial prevented ordinary downhill backtracking'
      END IF
      scale = 1.0_dp
      cusp_coordinate = [1.0_dp, 0.0_dp]
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, uphill_trial_gradient, scale, cusp_coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=9, &
                                          iterations=iterations, retain_progress=.TRUE., &
                                          check_stalled_segment=crossing_segment, check_reversal_segment=bracketed_cusp_segment)
      IF (converged .OR. iterations /= 9 .OR. segment_queries /= 0 .OR. &
          ABS(cusp_coordinate(1) - 0.19375_dp) > 1.e-12_dp .OR. cusp_coordinate(2) /= 0.0_dp) THEN
         ERROR STOP 'An uphill secant trial discarded a shorter resolved descent'
      END IF
      ! The uphill endpoint reverses only one tenth of the initial slope.
      coordinate = 0.0_dp
      segment_queries = 0
      CALL skala_constrained_stationarity(empty_constraints, weak_reversal_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, retain_progress=.TRUE., curvature_steps=.TRUE., &
                                          check_stalled_segment=crossing_segment, check_reversal_segment=bracketed_cusp_segment)
      IF (converged .OR. iterations /= 1 .OR. segment_queries /= 0 .OR. &
          ABS(coordinate(1) - 0.5_dp/11.0_dp) > 1.e-12_dp) THEN
         ERROR STOP 'A weak uphill slope reversal bypassed the shorter descent'
      END IF
      coordinate = 1.e-8_dp
      CALL skala_constrained_stationarity(empty_constraints, roundoff_cusp_gradient, cusp, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, interrupted=interrupted, &
                                          check_stalled_segment=roundoff_cusp_segment)
      IF (converged .OR. .NOT. interrupted .OR. iterations /= 1 .OR. &
          coordinate(1) /= 1.e-8_dp .OR. cusp%queries /= 1) THEN
         ERROR STOP 'An unresolved energy change hid a physical cusp behind accepted shortened trials'
      END IF
      cusp%queries = 0
      cusp%interrupt = .FALSE.
      coordinate = 1.e-8_dp
      CALL skala_constrained_stationarity(empty_constraints, roundoff_cusp_gradient, cusp, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, interrupted=interrupted, retain_progress=.TRUE., &
                                          check_stalled_segment=roundoff_cusp_segment)
      IF (converged .OR. interrupted .OR. iterations /= 1 .OR. cusp%queries /= 1 .OR. &
          coordinate(1) == 1.e-8_dp .OR. coordinate(1) /= cusp%last_coordinate) THEN
         ERROR STOP 'A rejected boundary query lost the accepted native trial state'
      END IF
      scale = 1.e-8_dp
      coordinate = 1.e-12_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=8, iterations=iterations)
      IF (.NOT. converged .OR. iterations > 8 .OR. NORM2(coordinate)/scale**2 > stationarity_tolerance) THEN
         ERROR STOP 'A steep quadratic exhausted its line search above coordinate resolution'
      END IF
      ! A numerical coordinate map must preserve the original derivative bound.
      scale = 1.e-6_dp
      coordinate = 0.5_dp*stationarity_tolerance*scale
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, iterations=iterations, &
                                          coordinate_scales=[1.0_dp/scale])
      IF (.NOT. converged .OR. iterations /= 0) ERROR STOP 'Preconditioning changed the original stopping bound'
      scale = 1.e6_dp
      coordinate = 2.0_dp*stationarity_tolerance*scale
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, iterations=iterations, &
                                          coordinate_scales=[1.0_dp/scale])
      IF (converged .OR. iterations /= 1) ERROR STOP 'Small scaled gradients hid a nonstationary original coordinate'
      scale = 1.0_dp
      coordinate = 1.0_dp
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, coordinate, &
                                          empty, stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, interrupted=interrupted, curvature_steps=.TRUE., &
                                          check_curvature_segment=interrupt_curvature_probe)
      IF (converged .OR. .NOT. interrupted .OR. iterations /= 1 .OR. coordinate(1) /= 1.0_dp) THEN
         ERROR STOP 'A coupled-curvature boundary lost the accepted point or bypassed its iteration budget'
      END IF
      scale = 1.0_dp
      pair = [0.3_dp, -0.2_dp]
      CALL skala_constrained_stationarity(empty_constraints, scaled_energy_gradient, scale, pair, &
                                          empty, stationarity_tolerance, converged, max_iterations=8, max_step=1.0_dp, &
                                          curvature_steps=.TRUE., precondition=extreme_inverse_curvature)
      IF (.NOT. converged .OR. NORM2(pair) > stationarity_tolerance) THEN
         ERROR STOP 'An unresolved inverse response prevented a known coupled minimum'
      END IF
      scale = 0.5_dp
      ridge = [1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      segment_queries = 0
      CALL skala_constrained_stationarity(curved_constraints, normal_ridge_gradient, scale, ridge, &
                                          [1.e-12_dp], stationarity_tolerance, converged, max_iterations=1, &
                                          iterations=iterations, interrupted=interrupted, curvature_steps=.TRUE., &
                                          check_stalled_segment=normal_ridge_segment)
      IF (converged .OR. .NOT. interrupted .OR. iterations /= 1 .OR. segment_queries /= 1 .OR. &
          ANY(ridge /= [1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp])) THEN
         ERROR STOP 'An inadmissible active normal was retained during tangent minimization'
      END IF
   END SUBROUTINE check_physical_stationarity

! **************************************************************************************************
!> \brief A failed reevaluation preserves the preceding feasible descent step.
! **************************************************************************************************
   SUBROUTINE check_retained_failed_constraint()
      INTEGER                                            :: iterations
      LOGICAL                                            :: converged, failed
      REAL(dp)                                           :: coordinate(2)

      failed = .FALSE.
      coordinate = [0.4_dp, 0.0_dp]
      CALL skala_constrained_stationarity(replayed_constraint, retained_step_energy, failed, coordinate, &
                                          [1.e-12_dp], stationarity_tolerance, converged, max_iterations=3, &
                                          iterations=iterations, retain_progress=.TRUE., report_iteration=fail_next_replay, &
                                          check_stalled_segment=continue_replayed_constraint)
      IF (converged .OR. iterations /= 2 .OR. .NOT. failed .OR. &
          ABS(coordinate(1) - 0.3_dp) > 1.e-14_dp .OR. coordinate(2) /= 0.0_dp) THEN
         ERROR STOP 'Failed constraint evaluation discarded the last feasible orbital step'
      END IF
   END SUBROUTINE check_retained_failed_constraint

! **************************************************************************************************
!> \brief Simulate a physical target whose fresh evaluation fails after an accepted step.
!> \param coordinate Current orbital coordinates.
!> \param values Constraint value for the second coordinate.
!> \param jacobian Constraint derivative.
!> \param context Whether the field evaluation has failed.
! **************************************************************************************************
   SUBROUTINE replayed_constraint(coordinate, values, jacobian, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: values(:), jacobian(:, :)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (LOGICAL)
         values(1) = coordinate(2)
         jacobian(1, :) = [0.0_dp, 1.0_dp]
         IF (context) THEN
            values(1) = 1.0_dp
            jacobian(1, :) = 0.0_dp
         END IF
      CLASS DEFAULT
         ERROR STOP 'Wrong constraint replay context'
      END SELECT
   END SUBROUTINE replayed_constraint

! **************************************************************************************************
!> \brief Quadratic energy with an interior feasible descent direction.
!> \param coordinate Current orbital coordinates.
!> \param energy Total energy.
!> \param gradient Energy derivative.
!> \param context Constraint replay state.
! **************************************************************************************************
   SUBROUTINE retained_step_energy(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      MARK_USED(context)
      gradient = coordinate
      energy = 0.5_dp*DOT_PRODUCT(coordinate, coordinate)
   END SUBROUTINE retained_step_energy

! **************************************************************************************************
!> \brief Make the field reevaluation fail after the first successful step.
!> \param step Current iteration.
!> \param energy Accepted energy.
!> \param gradient_norm Reduced gradient norm.
!> \param accepted Whether the step passed the energy test.
!> \param context Constraint replay state.
! **************************************************************************************************
   SUBROUTINE fail_next_replay(step, energy, gradient_norm, accepted, context)
      INTEGER, INTENT(IN)                                :: step
      REAL(dp), INTENT(IN)                               :: energy, gradient_norm
      LOGICAL, INTENT(IN)                                :: accepted
      CLASS(*), INTENT(INOUT)                            :: context

      MARK_USED(step)
      MARK_USED(energy)
      MARK_USED(gradient_norm)
      SELECT TYPE (context)
      TYPE IS (LOGICAL)
         IF (accepted) context = .TRUE.
      CLASS DEFAULT
         ERROR STOP 'Wrong constraint replay context'
      END SELECT
   END SUBROUTINE fail_next_replay

! **************************************************************************************************
!> \brief Continue to the physical reevaluation after the branch check.
!> \param first Accepted coordinates.
!> \param last Endpoint coordinates.
!> \param chart Fixed constraint chart.
!> \param context Constraint replay state.
!> \param interrupted Whether the branch interrupts the line search.
! **************************************************************************************************
   SUBROUTINE continue_replayed_constraint(first, last, chart, context, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: chart
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: interrupted

      MARK_USED(first)
      MARK_USED(last)
      MARK_USED(chart)
      MARK_USED(context)
      interrupted = .FALSE.
   END SUBROUTINE continue_replayed_constraint

! **************************************************************************************************
!> \brief A curved cusp has downhill normal directions even before its tangent is stationary.
!> \param coordinate Coordinates (u,v) with the cusp at v=|u|^2.
!> \param energy Quadratic tangent energy plus a sign-changing absolute normal term.
!> \param gradient Positive-side limiting derivative at the cusp.
!> \param context Value of u(1) where the absolute normal coefficient changes sign.
! **************************************************************************************************
   SUBROUTINE normal_ridge_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      REAL(dp)                                           :: normal, slope, tangent(3)

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         normal = coordinate(4) - SUM(coordinate(:3)**2)
         tangent = coordinate(:3) - [2.0_dp, 0.0_dp, 0.0_dp]
         energy = 0.5_dp*SUM(tangent**2) + (context - coordinate(1))*ABS(normal) + normal**2
         slope = (context - coordinate(1))*SIGN(1.0_dp, normal) + 2.0_dp*normal
         gradient(:3) = tangent - 2.0_dp*coordinate(:3)*slope
         gradient(1) = gradient(1) - ABS(normal)
         gradient(4) = slope
      CLASS DEFAULT
         ERROR STOP 'Invalid normal-ridge context'
      END SELECT
   END SUBROUTINE normal_ridge_gradient

! **************************************************************************************************
!> \brief Request release when the absolute normal coefficient is negative at the accepted state.
!> \param first Accepted feasible coordinates.
!> \param last Segment endpoint, equal to first for active-normal admission.
!> \param curve Feasible tangent chart.
!> \param context Sign-change coordinate for the analytical normal coefficient.
!> \param interrupted Whether a downhill normal direction requires release.
! **************************************************************************************************
   SUBROUTINE normal_ridge_segment(first, last, curve, context, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: interrupted

      MARK_USED(curve)
      segment_queries = segment_queries + 1
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         interrupted = ALL(first == last) .AND. context < first(1)
      CLASS DEFAULT
         ERROR STOP 'Invalid normal-ridge context'
      END SELECT
   END SUBROUTINE normal_ridge_segment

! **************************************************************************************************
!> \brief Supply the exact diagonal inverse response of the scaled quadratic control.
!> \param coordinate Current scaled coordinates.
!> \param context Positive coordinate scale.
!> \param inverse_diagonal Exact inverse diagonal.
!> \param available Whether the inverse response is supplied.
! **************************************************************************************************
   SUBROUTINE scaled_inverse_curvature(coordinate, context, inverse_diagonal, available)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(OUT)                              :: inverse_diagonal(:)
      LOGICAL, INTENT(OUT)                               :: available

      MARK_USED(coordinate)
      available = .TRUE.
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         inverse_diagonal = context**2
      CLASS DEFAULT
         ERROR STOP 'Invalid curvature-preconditioner context'
      END SELECT
   END SUBROUTINE scaled_inverse_curvature

! **************************************************************************************************
!> \brief Exercise a finite but unresolved diagonal inverse response.
!> \param coordinate Two physical coordinates.
!> \param context Unused callback context.
!> \param inverse_diagonal Declared extreme inverse response.
!> \param available Whether the response is supplied.
! **************************************************************************************************
   SUBROUTINE extreme_inverse_curvature(coordinate, context, inverse_diagonal, available)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(OUT)                              :: inverse_diagonal(:)
      LOGICAL, INTENT(OUT)                               :: available

      IF (SIZE(coordinate) /= 2) ERROR STOP 'Wrong coupled inverse-response control'
      inverse_diagonal = [1.0_dp, HUGE(1.0_dp)/2.0_dp]
      available = .TRUE.
   END SUBROUTINE extreme_inverse_curvature

! **************************************************************************************************
!> \brief Interrupt a nonzero coupled-curvature probe.
!> \param first Accepted coordinates.
!> \param last Proposed coordinates.
!> \param curve Fixed physical constraint chart.
!> \param context Unused callback context.
!> \param smooth Whether the segment remains differentiable.
!> \param interrupted Whether the probe is interrupted.
! **************************************************************************************************
   SUBROUTINE interrupt_curvature_probe(first, last, curve, context, smooth, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: smooth, interrupted

      MARK_USED(curve)
      smooth = .FALSE.
      interrupted = ANY(first /= last)
   END SUBROUTINE interrupt_curvature_probe

! **************************************************************************************************
!> \brief Detect a known threshold along a scaled physical orbital trial.
!> \param first Accepted coordinates.
!> \param last Proposed coordinates.
!> \param curve Fixed physical constraint chart.
!> \param context Positive coordinate scale.
!> \param interrupted Whether the segment crosses the threshold.
! **************************************************************************************************
   SUBROUTINE crossing_segment(first, last, curve, context, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: interrupted

      MARK_USED(curve)
      segment_queries = segment_queries + 1
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         IF (context <= 0.0_dp) ERROR STOP 'Nonpositive crossing coordinate scale'
      CLASS DEFAULT
         ERROR STOP 'Wrong crossing coordinate scale'
      END SELECT
      IF (SIZE(first) == 2) THEN
         interrupted = (first(2) - 0.3_dp*first(1))*(last(2) - 0.3_dp*last(1)) <= 0.0_dp
      ELSE
         interrupted = first(1) > 0.9_dp .AND. last(1) <= 0.9_dp
      END IF
   END SUBROUTINE crossing_segment

! **************************************************************************************************
!> \brief Verify that the short bracket preserves the physical cusp and accepted energy.
!> \param first Left bracket endpoint.
!> \param last Right bracket endpoint.
!> \param curve Current constraint chart.
!> \param context Scale of the shallow tangential energy.
!> \param reference_energy Energy at the last accepted point.
!> \param interrupted Whether the physical cusp is inside the shortened bracket.
! **************************************************************************************************
   SUBROUTINE bracketed_cusp_segment(first, last, curve, context, reference_energy, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      REAL(dp), INTENT(IN)                               :: reference_energy
      LOGICAL, INTENT(OUT)                               :: interrupted

      REAL(dp)                                           :: energy, gradient(2)

      CALL crossing_segment(first, last, curve, context, interrupted)
      CALL absolute_energy_gradient(first, energy, gradient, context)
      IF (.NOT. interrupted .OR. NORM2(last - first) >= 0.05_dp .OR. energy > reference_energy) THEN
         ERROR STOP 'A shortened bracket changed its physical event or energy reference'
      END IF
      segment_queries = -1
   END SUBROUTINE bracketed_cusp_segment

! **************************************************************************************************
!> \brief Absolute-value energy whose ordinary derivative cannot vanish at its minimum.
!> \param coordinate One absolute-value coordinate or two with a tilted cusp and shallow tangential curvature.
!> \param energy Exact nonsmooth energy.
!> \param gradient Positive-side derivative at zero and the ordinary derivative elsewhere.
!> \param context Positive absolute-value scale in one dimension, tangential curvature in two.
! **************************************************************************************************
   SUBROUTINE absolute_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         IF (SIZE(coordinate) == 2) THEN
            energy = 0.5_dp*context*coordinate(1)**2 + ABS(coordinate(2) - 0.3_dp*coordinate(1))
            gradient(2) = SIGN(1.0_dp, coordinate(2) - 0.3_dp*coordinate(1))
            gradient(1) = context*coordinate(1) - 0.3_dp*gradient(2)
         ELSE
            energy = context*ABS(coordinate(1))
            gradient(1) = SIGN(context, coordinate(1))
         END IF
      CLASS DEFAULT
         ERROR STOP 'Invalid absolute-value context'
      END SELECT
   END SUBROUTINE absolute_energy_gradient

! **************************************************************************************************
!> \brief Linear descent with a smooth rise before a long trial or its secant point.
!> \param coordinate Two real orbital coordinates. Only the first affects the energy.
!> \param energy Original scalar objective.
!> \param gradient Exact objective derivative.
!> \param context Select the profile with a positive slope at the long endpoint when equal to one.
! **************************************************************************************************
   SUBROUTINE uphill_trial_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      REAL(dp)                                           :: z

      gradient = 0.0_dp
      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         IF (context /= 1.0_dp) THEN
            z = MAX(0.0_dp, MIN(1.0_dp, (0.18_dp - coordinate(1))/0.08_dp))
            energy = coordinate(1) + 0.2_dp*z*z*(3.0_dp - 2.0_dp*z)
            gradient(1) = 1.0_dp - 15.0_dp*z*(1.0_dp - z)
         ELSE IF (coordinate(1) >= 0.15_dp) THEN
            z = MAX(0.0_dp, (0.2_dp - coordinate(1))/0.05_dp)
            energy = coordinate(1) + 0.1_dp*z*z*(3.0_dp - 2.0_dp*z)
            gradient(1) = 1.0_dp - 12.0_dp*z*(1.0_dp - z)
         ELSE
            z = (0.15_dp - coordinate(1))/0.05_dp
            energy = coordinate(1) + 0.1_dp + 0.05_dp*z*z
            gradient(1) = 1.0_dp - 2.0_dp*z
         END IF
      CLASS DEFAULT
         ERROR STOP 'Invalid uphill trial context'
      END SELECT
   END SUBROUTINE uphill_trial_gradient

! **************************************************************************************************
!> \brief Smooth objective with a weak slope reversal at the rejected upper endpoint.
!> \param coordinate Single scaled orbital coordinate.
!> \param energy Objective value.
!> \param gradient Exact objective derivative.
!> \param context Unused callback context.
! **************************************************************************************************
   SUBROUTINE weak_reversal_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      REAL(dp)                                           :: z

      MARK_USED(context)
      z = 10.0_dp*coordinate(1)
      energy = z*(-1.0_dp + z*(2.8_dp - 1.5_dp*z))
      gradient(1) = 10.0_dp*(-1.0_dp + z*(5.6_dp - 4.5_dp*z))
   END SUBROUTINE weak_reversal_gradient

! **************************************************************************************************
!> \brief A failed line search must retain its first feasible segment around the cusp.
!> \param first Accepted physical cusp coordinate.
!> \param last Original feasible trial, before backtracking collapses its interval.
!> \param curve Original physical constraint partition.
!> \param context Positive energy scale.
!> \param interrupted Return the original accepted coordinate for boundary treatment.
! **************************************************************************************************
   SUBROUTINE stalled_cusp_segment(first, last, curve, context, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: interrupted

      MARK_USED(curve)
      IF (first(1) /= 0.0_dp .OR. ABS(last(1) + 0.1_dp) > 1.e-14_dp) THEN
         ERROR STOP 'Stalled cusp search discarded its original feasible trial segment'
      END IF
      interrupted = .TRUE.
   END SUBROUTINE stalled_cusp_segment

! **************************************************************************************************
!> \brief A cusp near an independent energy zero, with decreasing gradient norm toward its minimum.
!> \param coordinate One real orbital coordinate.
!> \param energy E0+abs(x)+x**2/2.
!> \param gradient Ordinary one-sided derivative.
!> \param context Additive energy zero and last evaluated native coordinate.
! **************************************************************************************************
   SUBROUTINE roundoff_cusp_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (roundoff_cusp_context)
         energy = context%energy_zero + ABS(coordinate(1)) + 0.5_dp*coordinate(1)**2
         gradient(1) = SIGN(1.0_dp, coordinate(1)) + coordinate(1)
         context%last_coordinate = coordinate(1)
      CLASS DEFAULT
         ERROR STOP 'Invalid unresolved-energy cusp context'
      END SELECT
   END SUBROUTINE roundoff_cusp_gradient

! **************************************************************************************************
!> \brief Preserve the original wide segment and model a query restoring the previous native state.
!> \param first Last accepted coordinate.
!> \param last First feasible trial before shortening its interval.
!> \param curve Original physical constraint partition.
!> \param context Query count, requested interruption and last evaluated native coordinate.
!> \param interrupted Whether to return the last accepted state for physical boundary treatment.
! **************************************************************************************************
   SUBROUTINE roundoff_cusp_segment(first, last, curve, context, interrupted)
      REAL(dp), INTENT(IN)                               :: first(:), last(:)
      TYPE(skala_constraint_chart_type), INTENT(IN)      :: curve
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: interrupted

      MARK_USED(curve)
      SELECT TYPE (context)
      TYPE IS (roundoff_cusp_context)
         IF (first(1) /= 1.e-8_dp .OR. ABS(last(1) - first(1) + 0.1_dp) > 1.e-14_dp) THEN
            ERROR STOP 'An unresolved-energy cusp query lost its first feasible segment'
         END IF
         context%queries = context%queries + 1
         context%last_coordinate = first(1)
         interrupted = context%interrupt
      CLASS DEFAULT
         ERROR STOP 'Invalid unresolved-energy cusp context'
      END SELECT
   END SUBROUTINE roundoff_cusp_segment

! **************************************************************************************************
!> \brief Request termination after the first accepted line-search trial.
!> \param context Positive coordinate scale.
!> \param requested Whether one complete step has been accepted.
! **************************************************************************************************
   SUBROUTINE stop_after_first_step(context, requested)
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: requested

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         IF (context <= 0.0_dp) ERROR STOP 'Nonpositive stopped coordinate scale'
      CLASS DEFAULT
         ERROR STOP 'Wrong stopped coordinate scale'
      END SELECT
      stop_polls = stop_polls + 1
      requested = stop_polls >= 3
   END SUBROUTINE stop_after_first_step

! **************************************************************************************************
!> \brief Supply an unconstrained coordinate problem.
!> \param coordinate Trial coordinates.
!> \param values Empty residuals.
!> \param jacobian Empty residual derivatives.
!> \param context Energy-problem data, unused by the empty constraints.
! **************************************************************************************************
   SUBROUTINE empty_constraints(coordinate, values, jacobian, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: values(:), jacobian(:, :)
      CLASS(*), INTENT(INOUT)                            :: context

      IF (SIZE(coordinate) < 1 .OR. SIZE(values) /= 0 .OR. ANY(SHAPE(jacobian) /= [0, SIZE(coordinate)])) THEN
         ERROR STOP 'Wrong unconstrained-coordinate control'
      END IF
      values = 0.0_dp
      jacobian = 0.0_dp
   END SUBROUTINE empty_constraints

! **************************************************************************************************
!> \brief Differentiate E=2+r^2/2 for the scaled coordinate x=scale*r.
!> \param coordinate Scaled trial coordinate.
!> \param energy Physical energy.
!> \param gradient Derivative with respect to x.
!> \param context Coordinate scale.
! **************************************************************************************************
   SUBROUTINE scaled_energy_gradient(coordinate, energy, gradient, context)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(:)
      CLASS(*), INTENT(INOUT)                            :: context

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         gradient(:) = coordinate/context**2
         energy = 2.0_dp + 0.5_dp*DOT_PRODUCT(coordinate, gradient)
      CLASS DEFAULT
         ERROR STOP 'Wrong physical coordinate scale'
      END SELECT
   END SUBROUTINE scaled_energy_gradient

! **************************************************************************************************
!> \brief Check the derivative with respect to the original physical coordinate r.
!> \param coordinate Scaled trial coordinate.
!> \param context Coordinate scale.
!> \param converged Whether the physical energy derivative satisfies its bound.
! **************************************************************************************************
   SUBROUTINE scaled_physical_gradient(coordinate, context, converged)
      REAL(dp), INTENT(IN)                               :: coordinate(:)
      CLASS(*), INTENT(INOUT)                            :: context
      LOGICAL, INTENT(OUT)                               :: converged

      SELECT TYPE (context)
      TYPE IS (REAL(dp))
         converged = NORM2(coordinate)/context <= stationarity_tolerance
      CLASS DEFAULT
         ERROR STOP 'Wrong physical coordinate scale'
      END SELECT
   END SUBROUTINE scaled_physical_gradient

! **************************************************************************************************
!> \brief Physical-image inverse against a noncommuting matrix geometric sequence.
!>        Checks the exterior equation, Bloch limit, coupled response and real energy adjoint.
! **************************************************************************************************
   SUBROUTINE check_lattice_inverse()
      INTEGER, PARAMETER                                 :: nao = 2, np = 2, nr = 129, &
                                                            domains(3) = [3, 8, nr]

      COMPLEX(dp) :: b(np, nao, nr), bloch(np, nao), c(np, np, 3), c_padded(np, np, 16), &
         covector(np, nao, nr), db(np, nao, nr), db_bloch(np, nao), dc(np, np, 3), &
         dc_bloch(np, np), difference(np, nao, nr), exact(np, nao, nr), exact_bloch(np, nao), &
         exact_response(np, nao, nr + 1), gb(np, nao, nr), gc(np, np, 3), inverse(np, np), &
         k(np, np), response(np, nao, nr), samples(np, nao, nr, 2), solution(np, nao, nr)
      COMPLEX(dp), ALLOCATABLE                           :: residual(:, :, :), &
                                                            residual_samples(:, :, :, :), &
                                                            response_residual(:, :, :)
      INTEGER                                            :: i, images(3, nr), info, &
                                                            kernel_images(3, 3), &
                                                            padded_images(3, 16), padding, side, &
                                                            tail
      INTEGER, ALLOCATABLE                               :: residual_images(:, :), &
                                                            response_images(:, :)
      REAL(dp) :: bloch_bound, coefficient_bound, error, lower_bound, previous, previous_bound, &
         reduced_k(3), response_bloch_bound, response_bound, shift, tail_bound(2)
      TYPE(upf_inverse_lattice_type)                     :: lattice, shifted

      kernel_images(:, 1) = [0, 0, 0]
      kernel_images(:, 2) = [1, -2, 1]
      kernel_images(:, 3) = -kernel_images(:, 2)
      DO i = 1, nr
         images(:, i) = (i - 1)*kernel_images(:, 2)
      END DO
      c = CMPLX(0.0_dp, 0.0_dp, dp)
      c(:, :, 1) = RESHAPE([CMPLX(0.2_dp, 0.04_dp, dp), CMPLX(-0.1_dp, 0.03_dp, dp), &
                            CMPLX(0.07_dp, -0.08_dp, dp), CMPLX(-0.12_dp, 0.06_dp, dp)], [np, np])
      c(:, :, 2) = RESHAPE([CMPLX(0.12_dp, -0.03_dp, dp), CMPLX(0.08_dp, 0.01_dp, dp), &
                            CMPLX(-0.04_dp, 0.09_dp, dp), CMPLX(0.17_dp, 0.02_dp, dp)], [np, np])
      b = CMPLX(0.0_dp, 0.0_dp, dp)
      b(:, :, 1) = RESHAPE([CMPLX(0.8_dp, -0.3_dp, dp), CMPLX(-0.2_dp, 0.1_dp, dp), &
                            CMPLX(0.3_dp, 0.4_dp, dp), CMPLX(0.6_dp, -0.2_dp, dp)], [np, nao])
      k = c(:, :, 1)
      k(1, 1) = k(1, 1) + 1.0_dp
      k(2, 2) = k(2, 2) + 1.0_dp
      CALL invert_two(k, inverse)
      exact(:, :, 1) = MATMUL(inverse, b(:, :, 1))
      DO i = 2, nr
         exact(:, :, i) = -MATMUL(inverse, MATMUL(c(:, :, 2), exact(:, :, i - 1)))
      END DO
      previous = HUGE(0.0_dp)
      previous_bound = HUGE(0.0_dp)
      DO padding = 1, 3
         i = domains(padding)
         CALL upf_inverse_lattice_init(kernel_images, c, images(:, :i), lattice, info)
         CALL check(ABS(REAL(info, dp)), "Physical-image preconditioner")
         CALL upf_inverse_lattice_project(lattice, b(:, :, :i), solution(:, :, :i), 2.e-14_dp, info)
         CALL check(ABS(REAL(info, dp)), "Coupled physical-image solve")
         CALL check(MAXVAL(ABS(solution(:, :, :i) - exact(:, :, :i))), "Noncommuting inverse image sequence")
         CALL upf_inverse_lattice_residual(lattice, solution(:, :, :i), images(:, :1), b(:, :, :1), &
                                           residual_images, residual)
         tail = 0
         DO side = 1, SIZE(residual_images, 2)
            IF (ALL(residual_images(:, side) == i*kernel_images(:, 2))) tail = side
         END DO
         CALL check(MERGE(0.0_dp, 1.0_dp, tail > 0), "Exterior convolution equation retained", 0.0_dp)
         CALL check(MAXVAL(ABS(residual(:, :, tail) - MATMUL(c(:, :, 2), exact(:, :, i)))), &
                    "Independent exterior residual")
         error = MAXVAL(ABS(residual))
         CALL check(MERGE(0.0_dp, 1.0_dp, error < previous), "Image padding reduces the full residual", 0.0_dp)
         previous = error
         CALL upf_inverse_lattice_error_bounds(lattice, solution(:, :, :i), images(:, :1), b(:, :, :1), &
                                               coefficient_bound, bloch_bound, lower_bound, info)
         CALL check(ABS(REAL(info, dp)), "Uniform inverse bound established")
         difference = exact
         difference(:, :, :i) = difference(:, :, :i) - solution(:, :, :i)
         error = SQRT(SUM(ABS(difference)**2))
         CALL check(MAX(0.0_dp, error - coefficient_bound), "Full coefficient tail bounded", 0.0_dp)
         CALL check(MERGE(0.0_dp, 1.0_dp, bloch_bound < previous_bound), &
                    "Image padding reduces the uniform Bloch bound", 0.0_dp)
         previous_bound = bloch_bound
         reduced_k = [0.17_dp, 0.11_dp, -0.09_dp]
         CALL upf_inverse_lattice_bloch(kernel_images, c, reduced_k, k)
         k(1, 1) = k(1, 1) + 1.0_dp
         k(2, 2) = k(2, 2) + 1.0_dp
         CALL invert_two(k, inverse)
         exact_bloch = MATMUL(inverse, b(:, :, 1))
         CALL upf_inverse_lattice_bloch(images(:, :i), solution(:, :, :i), reduced_k, bloch)
         error = SQRT(SUM(ABS(bloch - exact_bloch)**2))
         CALL check(MAX(0.0_dp, error - bloch_bound), "Pointwise Bloch error bounded", 0.0_dp)
      END DO
      c_padded = CMPLX(0.0_dp, 0.0_dp, dp)
      c_padded(:, :, :3) = c
      padded_images(:, :3) = kernel_images
      DO i = 4, 16
         padded_images(:, i) = [i, 3*i, 0]
      END DO
      CALL upf_inverse_lattice_init(padded_images, c_padded, images, shifted, info)
      CALL check(ABS(REAL(info, dp)), "Zero kernel images preserve the preconditioner")
      CALL upf_inverse_lattice_project(shifted, b, samples(:, :, :, 1), 2.e-14_dp, info)
      CALL check(ABS(REAL(info, dp)), "Zero kernel images preserve the solve")
      CALL check(MAXVAL(ABS(samples(:, :, :, 1) - solution)), "Zero kernels preserve the physical operator")
      CALL upf_inverse_lattice_error_bounds(shifted, solution, images(:, :1), b(:, :, :1), &
                                            error, previous, lower_bound, info)
      CALL check(ABS(REAL(info, dp)), "Zero kernel images retain the uniform inverse bound")
      CALL check(ABS(error/coefficient_bound - 1.0_dp), "Zero kernels preserve the coefficient error bound", 1.e-9_dp)
      CALL check(ABS(previous/bloch_bound - 1.0_dp), "Zero kernels preserve the Bloch error bound", 1.e-9_dp)
      CALL upf_inverse_lattice_init(kernel_images(:, 3:1:-1), c(:, :, 3:1:-1), images(:, nr:1:-1), shifted, info)
      CALL check(ABS(REAL(info, dp)), "Reordered physical-image preconditioner")
      CALL upf_inverse_lattice_project(shifted, b(:, :, nr:1:-1), samples(:, :, :, 1), 2.e-14_dp, info)
      CALL check(ABS(REAL(info, dp)), "Reordered coupled image solve")
      CALL check(MAXVAL(ABS(samples(:, :, :, 1) - exact(:, :, nr:1:-1))), "Inverse preserves physical image order")
      DO side = 1, 2
         reduced_k = 0.0_dp
         IF (side == 2) reduced_k = [0.17_dp, 0.11_dp, -0.09_dp]
         CALL upf_inverse_lattice_bloch(kernel_images, c, reduced_k, k)
         k(1, 1) = k(1, 1) + 1.0_dp
         k(2, 2) = k(2, 2) + 1.0_dp
         CALL invert_two(k, inverse)
         exact_bloch = MATMUL(inverse, b(:, :, 1))
         CALL upf_inverse_lattice_bloch(images, solution, reduced_k, bloch)
         CALL check(MAXVAL(ABS(bloch - exact_bloch)), "Unaliased image sum agrees with the Bloch inverse")
         IF (side == 1) CALL check(MERGE(0.0_dp, 1.0_dp, MAXVAL(ABS(bloch - solution(:, :, 1))) > 0.01_dp), &
                                   "Gamma coefficients differ from the individual home image", 0.0_dp)
      END DO
      DO i = 1, nr
         db(:, :, i) = CMPLX(0.013_dp*COS(REAL(i, dp)), -0.009_dp*SIN(REAL(i, dp)), dp)
         covector(:, :, i) = CMPLX(0.07_dp*SIN(REAL(i, dp)), 0.11_dp*COS(REAL(i, dp)), dp)
         covector(1, 2, i) = CONJG(covector(1, 2, i))*0.3_dp
      END DO
      dc(:, :, 1) = c(:, :, 2)*0.2_dp
      dc(:, :, 2) = CONJG(TRANSPOSE(c(:, :, 1)))*0.11_dp
      dc(:, :, 3) = c(:, :, 1)*CMPLX(0.03_dp, -0.02_dp, dp)
      CALL upf_inverse_lattice_response(lattice, solution, db, dc, response, 2.e-14_dp, info)
      CALL check(ABS(REAL(info, dp)), "Coupled image response converged")
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_inverse_lattice_init(kernel_images, c + shift*dc, images, shifted, info)
         CALL check(ABS(REAL(info, dp)), "Perturbed image preconditioner")
         CALL upf_inverse_lattice_project(shifted, b + shift*db, samples(:, :, :, side), 2.e-14_dp, info)
         CALL check(ABS(REAL(info, dp)), "Perturbed coupled image solve")
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, 2) - samples(:, :, :, 1))/(2.0_dp*step) - response)), &
                 "Coupled image response against fresh inverse solves", 3.e-9_dp)
      CALL upf_inverse_lattice_response_residual(lattice, solution, response, images, db, dc, &
                                                 response_images, response_residual)
      CALL check(MAXVAL(ABS(response_residual(:, :, :nr))), "Interior coupled response equations")
      CALL upf_inverse_lattice_error_bounds(lattice, solution, images, b, coefficient_bound, bloch_bound, &
                                            lower_bound, info, response=response, overlaps_response=db, &
                                            coupling_response=dc, response_error=response_bound, &
                                            response_bloch_error=response_bloch_bound)
      CALL check(ABS(REAL(info, dp)), "Full coupled response bound established")
      k = c(:, :, 1)
      k(1, 1) = k(1, 1) + 1.0_dp
      k(2, 2) = k(2, 2) + 1.0_dp
      CALL invert_two(k, inverse)
      exact_response(:, :, 1) = -MATMUL(inverse, MATMUL(dc(:, :, 3), exact(:, :, 1)))
      DO i = 1, nr
         db_bloch = db(:, :, i) - MATMUL(dc(:, :, 1), exact(:, :, i))
         IF (i > 1) db_bloch = db_bloch - MATMUL(dc(:, :, 2), exact(:, :, i - 1))
         bloch = -MATMUL(inverse, MATMUL(c(:, :, 2), exact(:, :, i)))
         db_bloch = db_bloch - MATMUL(dc(:, :, 3), bloch)
         exact_response(:, :, i + 1) = MATMUL(inverse, db_bloch - MATMUL(c(:, :, 2), exact_response(:, :, i)))
      END DO
      difference = exact_response(:, :, 2:) - response
      error = SQRT(SUM(ABS(difference)**2) + SUM(ABS(exact_response(:, :, 1))**2))
      CALL check(MAX(0.0_dp, error - response_bound), "Full response coefficient tail bounded", 0.0_dp)
      CALL upf_inverse_lattice_bloch(kernel_images, c, reduced_k, k)
      k(1, 1) = k(1, 1) + 1.0_dp
      k(2, 2) = k(2, 2) + 1.0_dp
      CALL invert_two(k, inverse)
      exact_bloch = MATMUL(inverse, b(:, :, 1))
      CALL upf_inverse_lattice_bloch(images, db, reduced_k, db_bloch)
      CALL upf_inverse_lattice_bloch(kernel_images, dc, reduced_k, dc_bloch)
      exact_bloch = MATMUL(inverse, db_bloch - MATMUL(dc_bloch, exact_bloch))
      CALL upf_inverse_lattice_bloch(images, response, reduced_k, bloch)
      CALL check(MAX(0.0_dp, SQRT(SUM(ABS(bloch - exact_bloch)**2)) - response_bloch_bound), &
                 "Exterior Bloch response error bounded", 0.0_dp)
      tail_bound = [0.02_dp, 0.03_dp]
      error = coefficient_bound
      previous = bloch_bound
      CALL upf_inverse_lattice_error_bounds(lattice, solution, images, b, coefficient_bound, bloch_bound, &
                                            lower_bound, info, overlap_tail=tail_bound)
      CALL check(ABS(coefficient_bound - error - tail_bound(1)/lower_bound), "Omitted B l2 tail retained")
      CALL check(ABS(bloch_bound - previous - tail_bound(2)/lower_bound), "Omitted B l1 tail retained")
      ALLOCATE (residual_samples(np, nao, SIZE(response_images, 2), 2))
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_inverse_lattice_init(kernel_images, c + shift*dc, images, shifted, info)
         CALL upf_inverse_lattice_residual(shifted, samples(:, :, :, side), images, b + shift*db, &
                                           residual_images, residual)
         CALL check(REAL(MAXVAL(ABS(residual_images - response_images)), dp), "Identical physical residual support", 0.0_dp)
         residual_samples(:, :, :, side) = residual
      END DO
      CALL check(MAXVAL(ABS((residual_samples(:, :, :, 2) - residual_samples(:, :, :, 1))/(2.0_dp*step) - response_residual)), &
                 "Full exterior response residual against fresh kernels", 3.e-9_dp)
      CALL upf_inverse_lattice_adjoint(lattice, solution, covector, gb, gc, 2.e-14_dp, info)
      CALL check(ABS(REAL(info, dp)), "Coupled image adjoint converged")
      CALL check(ABS(REAL(SUM(CONJG(covector)*response) - SUM(CONJG(gb)*db) - SUM(CONJG(gc)*dc), dp)), &
                 "Complete shared-kernel image adjoint")
      CALL upf_inverse_lattice_project(lattice, b, samples(:, :, :, 1), 2.e-14_dp, info, max_iterations=1)
      CALL check(ABS(REAL(info - 1, dp)), "Unconverged lattice solve reports failure", 0.0_dp)
      CALL upf_inverse_lattice_residual(lattice, samples(:, :, :, 1), images, b, residual_images, residual)
      CALL check(MERGE(0.0_dp, 1.0_dp, MAXVAL(ABS(residual(:, :, :nr))) > 1.e-4_dp), &
                 "Failed solve retains its true interior residual", 0.0_dp)
      c = CMPLX(0.0_dp, 0.0_dp, dp)
      c(1, 1, 2) = 0.8_dp
      c(2, 2, 2) = 0.8_dp
      CALL upf_inverse_lattice_init(kernel_images, c, images(:, :1), shifted, info)
      CALL upf_inverse_lattice_bound(shifted, lower_bound, info)
      CALL check(ABS(REAL(info - 1, dp)) + ABS(lower_bound), "Inconclusive bound reports no certificate", 0.0_dp)
      CALL upf_inverse_lattice_project(shifted, b(:, :, :1), samples(:, :, :1, 1), 2.e-14_dp, info)
      CALL check(ABS(REAL(info, dp)), "Inconclusive uniform bound permits the finite solve")
      CALL upf_inverse_lattice_error_bounds(shifted, samples(:, :, :1, 1), images(:, :1), b(:, :, :1), &
                                            coefficient_bound, bloch_bound, lower_bound, info)
      CALL check(MERGE(0.0_dp, 1.0_dp, info == 1 .AND. coefficient_bound == HUGE(0.0_dp) .AND. &
                       bloch_bound == HUGE(0.0_dp)), "Uncertified errors are not reported as zero", 0.0_dp)

   END SUBROUTINE check_lattice_inverse
! **************************************************************************************************
!> \brief Independent two-projector inverse for the lattice geometric-series control.
!> \param matrix ...
!> \param inverse_matrix ...
! **************************************************************************************************
   SUBROUTINE invert_two(matrix, inverse_matrix)
      COMPLEX(dp), INTENT(IN)                            :: matrix(2, 2)
      COMPLEX(dp), INTENT(OUT)                           :: inverse_matrix(2, 2)

      inverse_matrix = RESHAPE([matrix(2, 2), -matrix(2, 1), -matrix(1, 2), matrix(1, 1)], [2, 2])/ &
                       (matrix(1, 1)*matrix(2, 2) - matrix(1, 2)*matrix(2, 1))
   END SUBROUTINE invert_two
! **************************************************************************************************
!> \brief PAW angular average and analytical Hartree correction for one s partial wave.
! **************************************************************************************************
   SUBROUTINE check_paw_onecenter()
      REAL(dp), PARAMETER                                :: c = SQRT(0.5_dp), occupation = 0.8_dp

      REAL(dp)                                           :: energy, potential(1, 1), &
                                                            rotations(3, 3, 2)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(paw_kind_type)                                :: cache
      TYPE(upf_projector_type)                           :: projectors

      pot%is_paw = .TRUE.
      pot%number_of_proj = 1
      ALLOCATE (pot%paw, pot%lbeta(1), pot%qijl(5, 1, 0:0))
      pot%lbeta = 0
      ALLOCATE (pot%r, SOURCE=[0.0_dp, 0.25_dp, 0.5_dp, 0.75_dp, 1.0_dp])
      pot%paw%cutoff_index = SIZE(pot%r)
      ALLOCATE (pot%rab(5), SOURCE=0.25_dp)
      ALLOCATE (pot%paw%rho_core(5), SOURCE=0.0_dp)
      ALLOCATE (pot%paw%ae_wfc, SOURCE=RESHAPE(SQRT(pot%r), [5, 1]))
      ALLOCATE (pot%paw%ps_wfc, SOURCE=0.5_dp*pot%paw%ae_wfc)
      pot%qijl(:, 1, 0) = 0.25_dp*pot%r
      CALL upf_projector_angular_init(pot%lbeta, 0, projectors)
      ! A half-turn exchanges the x axis with the xy diagonal. The six-point rule alone
      ! gives different fourth moments along these directions.
      rotations(:, :, 1) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      rotations(:, :, 2) = RESHAPE([c, c, 0.0_dp, c, -c, 0.0_dp, 0.0_dp, 0.0_dp, -1.0_dp], [3, 3])
      CALL init_lebedev_grids()
      CALL paw_kind_init(pot, projectors, 6, cache, rotations)
      CALL deallocate_lebedev_grids()
      ASSOCIATE (x => cache%xcgrid%directions(1, :), y => cache%xcgrid%directions(2, :), w => cache%xcgrid%wa)
         CALL check(ABS(SUM(w) - 4.0_dp*pi), 'PAW angular normalization')
         CALL check(ABS(SUM(w*(x**4 - (c*(x + y))**4))), 'PAW angular symmetry')
      END ASSOCIATE
      CALL paw_onecenter_hartree(cache%onecenter, RESHAPE([occupation], [1, 1]), energy, potential)
      ! The two radial sources are r and r/2. The s harmonic cancels the kernel's 4*pi factor.
      CALL check(ABS(energy - occupation**2/8.0_dp), 'PAW compensated Hartree energy', 2.e-15_dp)
      CALL check(ABS(potential(1, 1) - occupation/4.0_dp), 'PAW compensated Hartree derivative', 2.e-15_dp)
   END SUBROUTINE check_paw_onecenter
! **************************************************************************************************
!> \brief Cusped radial AE charge and signed-orbital kinetic fields with independent exact derivatives.
! **************************************************************************************************
   SUBROUTINE check_paw_core_fields()
      INTEGER                                            :: axis, order, point, side, support
      REAL(dp) :: curvature, density, derivative, exact(3), fd(5, 2), gradient(3), hessian(3, 3), &
         hessian_only(3, 3), motion(3), points(3, 3), radius, raw_slopes(6), samples(5, 2), &
         second, shift, slope, tau, tau_gradient(3), unit(3), value, x(3)
      TYPE(paw_core_kinetic_type)                        :: cache, empty
      TYPE(paw_xc_type)                                  :: grid

      ALLOCATE (grid%r(6), grid%core(6, 2), grid%core_gradient(6, 2))
      grid%r(:) = [0.01_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp]
      grid%core(:, 1) = MAX(2.0_dp - grid%r, 0.0_dp)**3
      grid%core_gradient(:, 1) = -3.0_dp*MAX(2.0_dp - grid%r, 0.0_dp)**2
      grid%core(:, 2) = 0.0_dp
      grid%core_gradient(:, 2) = 0.0_dp
      grid%has_ae_core = .TRUE.
      grid%core_support_index = 6
      ALLOCATE (cache%r, SOURCE=grid%r)
      ALLOCATE (cache%wave(6, 1), cache%slope(6, 1), cache%angular(1), cache%occupations(1), &
                cache%endpoint_curvature(1), cache%support_index(1))
      cache%endpoint_curvature = 0.0_dp
      cache%support_index = 6
      cache%wave(:, 1) = grid%core(:, 1)
      cache%slope(:, 1) = grid%core_gradient(:, 1)
      cache%angular = 0
      cache%occupations = 2
      cache%available = .TRUE.
      points(:, 1) = [0.0_dp, 0.0_dp, 0.7_dp]
      points(:, 2) = [0.31_dp, -0.42_dp, 0.53_dp]
      points(:, 3) = [0.003_dp, -0.004_dp, 0.0_dp]
      motion = [0.02_dp, -0.01_dp, 0.03_dp]
      DO point = 1, 3
         x = points(:, point)
         radius = SQRT(SUM(x**2))
         unit = x/radius
         slope = -3.0_dp*(2.0_dp - radius)**2
         CALL paw_xc_ae_core_cartesian(grid, x, density, gradient, hessian)
         CALL check(ABS(density - (2.0_dp - radius)**3), "Cusped AE core density")
         CALL check(MAXVAL(ABS(gradient - slope*unit)), "Cusped AE core gradient")
         DO axis = 1, 3
            exact = (6.0_dp*(2.0_dp - radius) - slope/radius)*unit*unit(axis)
            exact(axis) = exact(axis) + slope/radius
            CALL check(MAXVAL(ABS(hessian(:, axis) - exact)), "Cusped AE core Hessian", 3.e-11_dp)
         END DO
         CALL paw_xc_ae_core_cartesian(grid, x, density, hessian=hessian_only)
         CALL check(MAXVAL(ABS(hessian_only - hessian)), "AE core optional Hessian", 0.0_dp)
         CALL paw_core_kinetic_ae_cartesian(cache, x, tau, tau_gradient)
         CALL check(ABS(tau - 9.0_dp*(2.0_dp - radius)**4/fourpi), "Original signed AE core kinetic field")
         exact = -36.0_dp*(2.0_dp - radius)**3*unit/fourpi
         CALL check(MAXVAL(ABS(tau_gradient - exact)), "AE core kinetic gradient")
         DO order = 1, 2
            DO side = 1, 2
               shift = REAL(2*side - 3, dp)*step/REAL(order, dp)
               CALL paw_xc_ae_core_cartesian(grid, x + shift*motion, samples(1, side), samples(2:4, side))
               CALL paw_core_kinetic_ae_cartesian(cache, x + shift*motion, samples(5, side))
            END DO
            fd(:, order) = (samples(:, 2) - samples(:, 1))/(2.0_dp*step/REAL(order, dp))
         END DO
         exact = (4.0_dp*fd(2:4, 2) - fd(2:4, 1))/3.0_dp
         CALL check(ABS((4.0_dp*fd(1, 2) - fd(1, 1))/3.0_dp - DOT_PRODUCT(gradient, motion)), &
                    "Moving AE core density", 3.e-8_dp)
         CALL check(MAXVAL(ABS(exact - MATMUL(hessian, motion))), &
                    "Moving AE core gradient", 3.e-8_dp)
         CALL check(ABS((4.0_dp*fd(5, 2) - fd(5, 1))/3.0_dp - DOT_PRODUCT(tau_gradient, motion)), &
                    "Moving AE core kinetic field", 3.e-8_dp)
      END DO
      CALL paw_xc_ae_core_cartesian(grid, [3.0_dp, 0.0_dp, 0.0_dp], density, gradient, hessian)
      CALL paw_core_kinetic_ae_cartesian(cache, [3.0_dp, 0.0_dp, 0.0_dp], tau, tau_gradient)
      CALL check(ABS(density) + MAXVAL(ABS(gradient)) + MAXVAL(ABS(hessian)) + &
                 ABS(tau) + MAXVAL(ABS(tau_gradient)), "Verified original AE zero suffix", 0.0_dp)
      CALL paw_core_radial_slopes(grid%r, grid%core(:, 1), raw_slopes, curvature, support)
      CALL check(ABS(REAL(support - 5, dp)), "Core support starts at original zero suffix", 0.0_dp)
      CALL paw_core_radial_value(grid%r, grid%core(:, 1), raw_slopes, curvature, support, &
                                 grid%r(support - 1), value, derivative, second)
      CALL check(ABS(value - grid%core(support - 1, 1)) + ABS(derivative - raw_slopes(support - 1)) + &
                 ABS(second - curvature), "Core closure left value slope and curvature", 3.e-12_dp)
      DO point = 1, 6
         CALL paw_core_radial_value(grid%r, grid%core(:, 1), raw_slopes, curvature, support, &
                                    grid%r(point), value, derivative, second)
         CALL check(ABS(value - grid%core(point, 1)), "Unchanged original core samples", 3.e-12_dp)
      END DO
      CALL paw_core_radial_value(grid%r, grid%core(:, 1), raw_slopes, curvature, support, &
                                 grid%r(6), value, derivative, second)
      CALL check(ABS(value) + ABS(derivative) + ABS(second), "Core C2 zero endpoint", 0.0_dp)
      radius = 0.37_dp*grid%r(support - 1) + 0.63_dp*grid%r(support)
      CALL paw_core_radial_value(grid%r, grid%core(:, 1), raw_slopes, curvature, support, radius, value, derivative, second)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL paw_core_radial_value(grid%r, grid%core(:, 1), raw_slopes, curvature, support, radius + shift, &
                                    samples(1, side), samples(2, side), samples(3, side))
      END DO
      CALL check(ABS((samples(1, 2) - samples(1, 1))/(2.0_dp*step) - derivative), "Core quintic first derivative", 3.e-8_dp)
      CALL check(ABS((samples(2, 2) - samples(2, 1))/(2.0_dp*step) - second), "Core quintic second derivative", 3.e-8_dp)
      grid%core = 0.0_dp
      grid%core_gradient = 0.0_dp
      grid%has_ae_core = .FALSE.
      empty%available = .TRUE.
      CALL paw_xc_ae_core_cartesian(grid, [0.0_dp, 0.0_dp, 0.0_dp], density, gradient, hessian)
      CALL paw_core_kinetic_ae_cartesian(empty, [0.0_dp, 0.0_dp, 0.0_dp], tau, tau_gradient)
      CALL check(ABS(density) + MAXVAL(ABS(gradient)) + MAXVAL(ABS(hessian)) + &
                 ABS(tau) + MAXVAL(ABS(tau_gradient)), "Core-free AE origin", 0.0_dp)
   END SUBROUTINE check_paw_core_fields

! **************************************************************************************************
!> \brief PAW charge correction, frozen-core counting and phases on a finite spherical shell rule.
! **************************************************************************************************
   SUBROUTINE check_paw_density_fourier()
      COMPLEX(dp) :: density(3, 2), dpaw(1, 1, 2), expected, field(3), local_field(3), &
         matrix_projected(2, 2, 2), phase, projected(1, 1, 2), response(3, 2), restricted(3, 1), &
         samples(3, 2, 2)
      INTEGER                                            :: ig, pair, processes, rank, side, spin
      REAL(dp) :: core_energy, dg(3, 3), dposition(3), dvolume, g(3, 3), local_operator(1, 1), &
         matrix_operator(2, 2), norm_g, parallel_core, parallel_operator(1, 1), position(3), &
         potential(6, 4), radial(4), shift, trace
      TYPE(paw_kind_type)                                :: kind, matrix_kind

      kind%active = .TRUE.
      kind%onecenter%nproj = 1
      kind%onecenter%npair = 1
      kind%onecenter%lmax = 0
      ALLOCATE (kind%onecenter%pair_index(1, 1), SOURCE=1)
      ALLOCATE (kind%onecenter%gaunt(1, 1, 1), SOURCE=1.0_dp/SQRT(fourpi))
      ASSOCIATE (grid => kind%xcgrid)
         grid%nr = 4
         grid%na = 6
         grid%nval = 4
         grid%npair = 1
         grid%lmax = 0
         ALLOCATE (grid%r(4), grid%wr(4), grid%core(4, 2), grid%radial(4, 1, 0:0, 2))
         ALLOCATE (grid%wa(6), SOURCE=fourpi/6.0_dp)
         ALLOCATE (grid%harmonics(6, 1), SOURCE=1.0_dp/SQRT(fourpi))
         grid%r(:) = [0.0_dp, 0.2_dp, 0.6_dp, 1.1_dp]
         grid%wr(:) = [0.0_dp, 0.11_dp, 0.21_dp, 0.31_dp]
         grid%core(:, 1) = 0.4_dp*EXP(-grid%r)
         grid%core(:, 2) = 0.0_dp
         grid%radial(:, 1, 0, 1) = EXP(-grid%r)
         grid%radial(:, 1, 0, 2) = 0.7_dp*EXP(-2.0_dp*grid%r)
         ALLOCATE (grid%kinetic_radial(4, 1, 0:0, 2), SOURCE=2.3_dp*grid%radial)
         DO spin = 1, 2
            CALL paw_xc_point_adjoint(grid, kind%onecenter, 3, 2, spin, .FALSE., local_operator)
            CALL check(ABS(local_operator(1, 1) - grid%radial(3, 1, 0, spin)/fourpi), &
                       'PAW density point transpose', 3.e-15_dp)
            CALL paw_xc_point_adjoint(grid, kind%onecenter, 3, 2, spin, .TRUE., local_operator)
            CALL check(ABS(local_operator(1, 1) - grid%kinetic_radial(3, 1, 0, spin)/fourpi), &
                       'PAW kinetic point transpose', 3.e-15_dp)
         END DO
         projected(1, 1, :) = [0.7_dp, 0.2_dp]
         position = [0.3_dp, -0.2_dp, 0.1_dp]
         g(:, 1) = 0.0_dp
         g(:, 2) = [0.7_dp, -0.4_dp, 0.2_dp]
         g(:, 3) = -g(:, 2)
         CALL qs_upf_inverse_paw_density_fourier(kind, projected, g, position, 11.0_dp, density)
         DO ig = 1, 3
            norm_g = NORM2(g(:, ig))
            radial = 1.0_dp
            IF (norm_g > 0.0_dp) radial(2:) = SIN(norm_g*grid%r(2:))/(norm_g*grid%r(2:))
            phase = EXP(CMPLX(0.0_dp, -DOT_PRODUCT(g(:, ig), position), dp))/11.0_dp
            DO spin = 1, 2
               expected = phase*SUM(grid%wr*radial*(REAL(projected(1, 1, spin), dp)* &
                                                    (grid%radial(:, 1, 0, 1) - grid%radial(:, 1, 0, 2)) + &
                                                    fourpi*grid%core(:, 1)/2.0_dp))
               CALL check(ABS(density(ig, spin) - expected), 'PAW Fourier density and core', 3.e-13_dp)
            END DO
         END DO
         field = [CMPLX(0.19_dp, 0.0_dp, dp), CMPLX(0.07_dp, 0.11_dp, dp), CMPLX(0.07_dp, -0.11_dp, dp)]
         CALL qs_upf_inverse_paw_density_adjoint(kind, g, position, 11.0_dp, field, local_operator, core_energy)
         trace = SUM(REAL(projected, dp))*local_operator(1, 1) + core_energy
         CALL check(ABS(trace - REAL(SUM(CONJG(SUM(density, DIM=2))*field), dp)), &
                    'PAW Fourier potential transpose and one frozen core', 3.e-13_dp)
         CALL comm%get_rank(rank)
         CALL comm%get_size(processes)
         local_field = field
         DO ig = 1, SIZE(field)
            IF (MOD(ig - 1, processes) /= rank) local_field(ig) = CMPLX(0.0_dp, 0.0_dp, dp)
         END DO
         CALL qs_upf_inverse_paw_density_adjoint(kind, g, position, 11.0_dp, local_field, &
                                                 parallel_operator, parallel_core, comm)
         CALL check(MAXVAL(ABS(parallel_operator - local_operator)) + ABS(parallel_core - core_energy), &
                    'PAW distributed Fourier potential transpose', 3.e-13_dp)
         dpaw = 0.03_dp*projected
         dg = -0.017_dp*g
         dvolume = 0.051_dp*11.0_dp
         dposition = [0.01_dp, -0.02_dp, 0.03_dp]
         CALL qs_upf_inverse_paw_density_fourier(kind, projected, g, position, 11.0_dp, density, response, &
                                                 dpaw, dg, dposition, dvolume)
         DO side = 1, 2
            shift = REAL(2*side - 3, dp)*step
            CALL qs_upf_inverse_paw_density_fourier(kind, projected + shift*dpaw, g + shift*dg, &
                                                    position + shift*dposition, 11.0_dp + shift*dvolume, samples(:, :, side))
         END DO
         CALL check(MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 1))/(2.0_dp*step) - response)), &
                    'PAW projected-density and geometry response including frozen core', 3.e-10_dp)
         projected(:, :, 1) = SUM(projected, DIM=3)
         CALL qs_upf_inverse_paw_density_fourier(kind, projected(:, :, :1), g, position, 11.0_dp, restricted)
         CALL check(MAXVAL(ABS(restricted(:, 1) - SUM(density, DIM=2))), 'PAW Fourier spin sum', 3.e-13_dp)
         ! The scalar-field transpose must reproduce the existing Fourier zero mode, including the AE core once.
         grid%core(:, 2) = 0.13_dp*EXP(-2.0_dp*grid%r)
         potential = 1.0_dp
         CALL qs_upf_inverse_paw_local_operator(kind, potential, local_operator, core_energy)
         CALL check(ABS(REAL(projected(1, 1, 1), dp)*local_operator(1, 1) + core_energy - &
                        11.0_dp*REAL(restricted(1, 1), dp)), 'PAW scalar-field charge transpose', 3.e-13_dp)
         CALL qs_upf_inverse_paw_density_fourier(kind, projected, g(:, :0), position, 11.0_dp, density(:0, :))
         CALL qs_upf_inverse_paw_density_adjoint(kind, g(:, :0), position, 11.0_dp, field(:0), local_operator, core_energy)
         CALL check(MAXVAL(ABS(local_operator)) + ABS(core_energy), 'Empty PAW Fourier potential transpose', 3.e-15_dp)
      END ASSOCIATE
      CALL check_gth_paw_local(kind)
      ! Distinct radial pairs expose off-diagonal projector multiplicities.
      matrix_kind = kind
      matrix_kind%onecenter%nproj = 2
      matrix_kind%onecenter%npair = 3
      matrix_kind%xcgrid%npair = 3
      DEALLOCATE (matrix_kind%onecenter%pair_index, matrix_kind%onecenter%gaunt, matrix_kind%xcgrid%radial)
      ALLOCATE (matrix_kind%onecenter%pair_index(2, 2), matrix_kind%onecenter%gaunt(2, 2, 1))
      ALLOCATE (matrix_kind%xcgrid%radial(4, 3, 0:0, 2))
      matrix_kind%onecenter%pair_index(:, :) = RESHAPE([1, 2, 2, 3], [2, 2])
      matrix_kind%onecenter%gaunt = 1.0_dp/SQRT(fourpi)
      DO pair = 1, 3
         matrix_kind%xcgrid%radial(:, pair, 0, :) = REAL(pair, dp)*kind%xcgrid%radial(:, 1, 0, :)
      END DO
      matrix_projected(:, :, 1) = RESHAPE([CMPLX(0.7_dp, 0.0_dp, dp), CMPLX(0.1_dp, -0.03_dp, dp), &
                                           CMPLX(0.1_dp, 0.03_dp, dp), CMPLX(0.2_dp, 0.0_dp, dp)], [2, 2])
      matrix_projected(:, :, 2) = 0.4_dp*matrix_projected(:, :, 1)
      CALL qs_upf_inverse_paw_density_fourier(matrix_kind, matrix_projected, g, position, 11.0_dp, density)
      CALL qs_upf_inverse_paw_density_adjoint(matrix_kind, g, position, 11.0_dp, field, matrix_operator, core_energy)
      trace = SUM(REAL(SUM(matrix_projected, DIM=3), dp)*matrix_operator) + core_energy
      CALL check(ABS(trace - REAL(SUM(CONJG(SUM(density, DIM=2))*field), dp)), &
                 'PAW off-diagonal Fourier projector transpose', 3.e-13_dp)
   END SUBROUTINE check_paw_density_fourier

! **************************************************************************************************
!> \brief Check GTH local fields against original PAW valence and core contributions.
!> \param paw_kind Original PAW quadrature control.
! **************************************************************************************************
   SUBROUTINE check_gth_paw_local(paw_kind)
      TYPE(paw_kind_type), INTENT(IN)                    :: paw_kind

      COMPLEX(dp)                                        :: derivative(2, 2), dw(2, 2), &
                                                            matrix(2, 2), minus(2, 2), plus(2, 2)
      INTEGER                                            :: atom
      REAL(dp)                                           :: cell_motion(3, 3), core, core_minus, &
                                                            core_plus, dcore, motion(3, 3), step
      TYPE(atomic_kind_type), TARGET                     :: atom_kinds(3)
      TYPE(particle_type)                                :: particles(3)
      TYPE(paw_kind_type)                                :: paw(2)
      TYPE(qs_kind_type)                                 :: kinds(2)
      TYPE(qs_upf_inverse_type)                          :: frame, shifted

      paw(1) = paw_kind
      ALLOCATE (paw(1)%xcgrid%directions(3, 6), SOURCE=0.0_dp)
      DO atom = 1, 3
         paw(1)%xcgrid%directions(atom, 2*atom - 1:2*atom) = [1.0_dp, -1.0_dp]
         atom_kinds(atom)%kind_number = 1
         particles(atom)%atomic_kind => atom_kinds(atom)
      END DO
      atom_kinds(2)%kind_number = 2
      ALLOCATE (kinds(2)%gth_potential)
      kinds(2)%gth_potential%nexp_ppl = 2
      kinds(2)%gth_potential%alpha_ppl = 0.47_dp
      ALLOCATE (kinds(2)%gth_potential%cexp_ppl(2))
      kinds(2)%gth_potential%cexp_ppl = [-1.4_dp, 0.3_dp]
      ALLOCATE (frame%center_atoms, SOURCE=[1, 3])
      ALLOCATE (frame%center_kinds, SOURCE=[1, 1])
      ALLOCATE (frame%projector_first, SOURCE=[1, 2])
      ALLOCATE (frame%projector_last, SOURCE=[1, 2])
      ALLOCATE (frame%positions, SOURCE=RESHAPE([0.1_dp, -0.2_dp, 0.3_dp, 0.7_dp, 0.4_dp, -0.6_dp, &
                                                 -0.5_dp, 0.8_dp, 0.2_dp], [3, 3]))
      frame%cell = RESHAPE([2.2_dp, 0.1_dp, 0.0_dp, 0.2_dp, 2.3_dp, 0.1_dp, 0.0_dp, -0.1_dp, 2.1_dp], [3, 3])
      ALLOCATE (frame%images, SOURCE=RESHAPE([0, 0, 0, 1, -1, 0], [3, 2]))
      ALLOCATE (frame%coefficients, SOURCE=RESHAPE([CMPLX(0.7_dp, 0.1_dp, dp), CMPLX(-0.2_dp, 0.3_dp, dp), &
                                                    CMPLX(0.4_dp, -0.2_dp, dp), CMPLX(0.1_dp, 0.5_dp, dp)], [2, 2]))
      dw = 0.13_dp*CONJG(frame%coefficients)
      motion = 0.17_dp*frame%positions
      cell_motion = 0.11_dp*TRANSPOSE(frame%cell)
      matrix = 0.0_dp
      derivative = 0.0_dp
      core = 0.0_dp
      dcore = 0.0_dp
      CALL qs_upf_inverse_gth_local_paw(frame, kinds, particles, paw, matrix, core, derivative, dcore, &
                                        dw, motion, cell_motion)
      step = 1.e-5_dp
      shifted = frame
      shifted%positions(:, :) = frame%positions + step*motion
      shifted%cell = frame%cell + step*cell_motion
      shifted%coefficients(:, :) = frame%coefficients + step*dw
      plus = 0.0_dp
      core_plus = 0.0_dp
      CALL qs_upf_inverse_gth_local_paw(shifted, kinds, particles, paw, plus, core_plus)
      shifted%positions(:, :) = frame%positions - step*motion
      shifted%cell = frame%cell - step*cell_motion
      shifted%coefficients(:, :) = frame%coefficients - step*dw
      minus = 0.0_dp
      core_minus = 0.0_dp
      CALL qs_upf_inverse_gth_local_paw(shifted, kinds, particles, paw, minus, core_minus)
      CALL check(MAXVAL(ABS((plus - minus)/(2.0_dp*step) - derivative)), 'GTH PAW local AO response', 2.e-9_dp)
      CALL check(ABS((core_plus - core_minus)/(2.0_dp*step) - dcore), 'GTH PAW local core response', 2.e-9_dp)
      derivative = 0.0_dp
      dcore = 0.0_dp
      motion = 0.23_dp
      cell_motion = 0.0_dp
      dw = 0.0_dp
      CALL qs_upf_inverse_gth_local_paw(frame, kinds, particles, paw, response=derivative, core_response=dcore, &
                                        coefficients_response=dw, atom_response=motion, cell_response=cell_motion)
      CALL check(MAX(MAXVAL(ABS(derivative)), ABS(dcore)), 'GTH PAW local rigid translation', 1.e-14_dp)
      kinds(2)%ghost = .TRUE.
      plus = matrix
      core_plus = core
      CALL qs_upf_inverse_gth_local_paw(frame, kinds, particles, paw, plus, core_plus)
      CALL check(MAX(MAXVAL(ABS(plus - matrix)), ABS(core_plus - core)), 'GTH PAW local empty selection', 1.e-14_dp)
      DEALLOCATE (kinds(2)%gth_potential%cexp_ppl)
      DEALLOCATE (kinds(2)%gth_potential)
   END SUBROUTINE check_gth_paw_local
! **************************************************************************************************
!> \brief Atomic hard-projector orientation, full kinetic matrix and exact NC reduction.
!> \param comm Native control communicator.
! **************************************************************************************************
   SUBROUTINE check_atomic_projectors(comm)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm

      INTEGER, PARAMETER                                 :: nb = 3, np = 5, nr = 33

      COMPLEX(dp) :: coefficient_overlap(np, 2), coefficient_response(np, 2), &
         delta_kinetic(np, 2), delta_overlap(np, 2), exact_operator(2, 2), identity(nb, nb), &
         kinetic_overlap(np, 2), kinetic_response(np, 2), kinetic_samples(np, 2, 2), &
         laplacian(np, 2), local_samples(2, 2, 2), metric_samples(2, 2, 2), mixed(2, 2), &
         overlap(np, 2), response(np, 2), rotation(nb, nb), samples(np, 2, 2), &
         shifted_overlap(np, 2)
      COMPLEX(dp), ALLOCATABLE :: kinetic_residual(:, :), local_kinetic(:, :), &
         local_kinetic_response(:, :), local_metric(:, :), local_metric_response(:, :), &
         metric_residual(:, :)
      INTEGER                                            :: axis, i, images(3, 3), info, ir, j, side
      REAL(dp) :: ao_center(3), cell(3, 3), center(3), dao(3), dc(3, 3), dcenter(3), delta, &
         directions(3, 6), displacement(3), dk(3), expected(np, np), full_kinetic(np, np), &
         hard_overlap(1, np, 4), kernel(np, np), norm_difference, original_overlap(1, np, 4), r, &
         reduced_k(3), shape
      REAL(dp), ALLOCATABLE                              :: radial_kinetic(:, :), weights(:)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(qs_upf_inverse_type)                          :: frame, shifted_frame
      TYPE(upf_inverse_atomic_type)                      :: atomic
      TYPE(upf_inverse_kinetic_type)                     :: kinetic
      TYPE(upf_projector_type)                           :: original

      pot%pseudo_type = "USPP"
      pot%is_ultrasoft = .TRUE.
      pot%number_of_proj = nb
      ALLOCATE (pot%r(nr), pot%rab(nr), pot%lbeta(nb), pot%beta(nr, nb), pot%dion(nb, nb), pot%qij(nb, nb), pot%partial_waves)
      ALLOCATE (pot%partial_waves%ae_wfc(nr, nb), pot%partial_waves%ps_wfc(nr, nb), &
                pot%partial_waves%angular_momenta(nb))
      pot%r(:) = [(REAL(i - 1, dp)/16.0_dp, i=1, nr)]
      pot%rab = 1.0_dp/16.0_dp
      pot%lbeta(:) = [0, 0, 1]
      pot%partial_waves%angular_momenta(:) = pot%lbeta
      pot%dion = 0.0_dp
      pot%dion(1:2, 1:2) = RESHAPE([0.8_dp, -0.2_dp, -0.2_dp, 0.5_dp], [2, 2])
      pot%dion(3, 3) = 0.3_dp
      DO j = 1, nb
         DO ir = 1, nr
            r = pot%r(ir)
            shape = 0.0_dp
            IF (r < 1.5_dp) shape = (1.0_dp - (r/1.5_dp)**2)**3
            pot%beta(ir, j) = 0.3_dp*REAL(j + 1, dp)*r**pot%lbeta(j)*shape*(1.0_dp + 0.07_dp*j*r*r)
            pot%partial_waves%ps_wfc(ir, j) = r**(pot%lbeta(j) + 1)*(0.7_dp + 0.1_dp*j*r*r)
            delta = 0.2_dp*r**(pot%lbeta(j) + 1)*shape/REAL(j, dp)
            pot%partial_waves%ae_wfc(ir, j) = pot%partial_waves%ps_wfc(ir, j) + delta
         END DO
      END DO
      pot%qij = 0.0_dp
      DO j = 1, nb
         DO i = 1, nb
            IF (pot%lbeta(i) /= pot%lbeta(j)) CYCLE
            pot%qij(i, j) = SUM(upf_radial_weights(pot)*( &
                                pot%partial_waves%ae_wfc(:, i)*pot%partial_waves%ae_wfc(:, j) - &
                                pot%partial_waves%ps_wfc(:, i)*pot%partial_waves%ps_wfc(:, j))) + 0.01_dp*i*j
         END DO
      END DO
      CALL upf_inverse_atomic_init(pot, 3, atomic, info)
      IF (info /= 0 .OR. .NOT. atomic%inverse%ready) ERROR STOP 'Atomic inverse factorization failed'
      CALL upf_projector_init(pot, 1, original)
      identity = CMPLX(0.0_dp, 0.0_dp, dp)
      DO i = 1, nb
         identity(i, i) = CMPLX(1.0_dp, 0.0_dp, dp)
      END DO
      CALL upf_inverse_project(atomic%inverse, identity, rotation)
      displacement = [0.2_dp, -0.1_dp, 0.3_dp]
      CALL upf_projector_overlap(original, 0, [0.4_dp], displacement, 1, original_overlap)
      CALL upf_projector_overlap(atomic%hard, 0, [0.4_dp], displacement, 1, hard_overlap)
      DO axis = 1, 4
         CALL check(MAXVAL(ABS(hard_overlap(1, :2, axis) - &
                               MATMUL(REAL(rotation(:2, :2), dp), original_overlap(1, :2, axis)))), &
                    'Hard projector bras use K inverse including Gaussian derivatives')
      END DO
      CALL upf_inverse_kinetic_init(pot, kinetic)
      CALL upf_inverse_kinetic_matrix(pot, kinetic, radial_kinetic)
      directions = 0.0_dp
      DO axis = 1, 3
         directions(axis, 2*axis - 1) = 1.0_dp
         directions(axis, 2*axis) = -1.0_dp
      END DO
      ALLOCATE (weights, SOURCE=upf_radial_weights(pot)*pot%r**2)
      full_kinetic = 0.0_dp
      DO ir = 1, nr
         DO side = 1, 6
            CALL upf_inverse_kinetic_evaluate(kinetic, pot%r(ir)*directions(:, side), kernel)
            full_kinetic = full_kinetic + fourpi*weights(ir)*kernel/6.0_dp
         END DO
      END DO
      CALL check(MAXVAL(ABS(full_kinetic - atomic%kinetic)), 'Kinetic matrix angular integration and magnetic selection')
      IF (ABS(radial_kinetic(1, 2)) <= 1.e-6_dp) ERROR STOP 'Missing off-diagonal atomic kinetic correction'
      expected = original%d - full_kinetic
      CALL check(MAXVAL(ABS(atomic%hard%d - expected)), 'Reduced hard coupling is original D minus full kinetic matrix')
      expected = 0.0_dp
      DO j = 1, np
         DO i = 1, np
            IF (original%angular_index(i) /= original%angular_index(j)) CYCLE
            norm_difference = 0.01_dp*original%radial_index(i)*original%radial_index(j)
            expected(i, j) = norm_difference
         END DO
      END DO
      CALL check(MAXVAL(ABS(atomic%metric - expected)), 'Original norm residual is retained after hard reconstruction')
      NULLIFY (basis)
      CALL allocate_gto_basis_set(basis)
      basis%nset = 1
      basis%nsgf = 2
      ALLOCATE (basis%lmax(1), basis%npgf(1), basis%nsgf_set(1), basis%nshell(1), basis%l(1, 1), basis%first_sgf(1, 1), &
                basis%last_sgf(1, 1), basis%zet(2, 1), basis%sphi(2, 2))
      basis%lmax = 0
      basis%npgf = 2
      basis%nsgf_set = 2
      basis%nshell = 1
      basis%l = 0
      basis%first_sgf = 1
      basis%last_sgf = 2
      basis%zet(:, 1) = [0.4_dp, 0.9_dp]
      basis%sphi(:, :) = RESHAPE([0.6_dp, -0.2_dp, 0.3_dp, 0.8_dp], [2, 2])
      images = 0
      images(1, :) = [-1, 0, 1]
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = 1.7_dp + 0.2_dp*axis
      END DO
      dc = RESHAPE([(0.002_dp*i, i=1, 9)], [3, 3])
      center = [0.2_dp, -0.1_dp, 0.3_dp]
      ao_center = [-0.1_dp, 0.3_dp, 0.2_dp]
      dcenter = [0.01_dp, -0.02_dp, 0.03_dp]
      dao = [-0.02_dp, 0.03_dp, 0.01_dp]
      reduced_k = [0.23_dp, -0.17_dp, 0.11_dp]
      dk = [0.004_dp, -0.002_dp, 0.003_dp]
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, ao_center, cell, images, reduced_k, &
                                         overlap, response, dcenter, dao, dc, dk, kinetic_overlap, kinetic_response)
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center + delta*dcenter, ao_center + delta*dao, &
                                            cell + delta*dc, images, reduced_k + delta*dk, samples(:, :, side), &
                                            kinetic=kinetic_samples(:, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 1))/(2.0_dp*step) - response)), &
                 'Atomic hard projector joint atom cell and complex Bloch response', 3.e-9_dp)
      CALL check(MAXVAL(ABS((kinetic_samples(:, :, 2) - kinetic_samples(:, :, 1))/(2.0_dp*step) - kinetic_response)), &
                 'Atomic Gaussian kinetic projector joint geometry and Bloch response', 3.e-9_dp)
      laplacian = CMPLX(0.0_dp, 0.0_dp, dp)
      DO axis = 1, 3
         DO side = 1, 2
            displacement = ao_center
            displacement(axis) = displacement(axis) + REAL(2*side - 3, dp)*1.e-3_dp
            CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, displacement, cell, images, reduced_k, shifted_overlap)
            laplacian = laplacian + shifted_overlap - overlap
         END DO
      END DO
      CALL check(MAXVAL(ABS(-0.5_dp*laplacian/1.e-6_dp - kinetic_overlap)), &
                 'Gaussian kinetic overlap from independent AO-center second differences', 2.e-7_dp)
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%difference, center, ao_center, cell, images, reduced_k, &
                                         delta_overlap, kinetic=delta_kinetic)
      CALL upf_inverse_atomic_residual(atomic, overlap, delta_overlap, delta_kinetic, kinetic_residual, metric_residual)
      mixed = MATMUL(CONJG(TRANSPOSE(delta_kinetic)), overlap)
      exact_operator = -mixed - CONJG(TRANSPOSE(mixed)) + &
                       MATMUL(CONJG(TRANSPOSE(overlap)), MATMUL(atomic%difference_kinetic + original%d, overlap))
      CALL check(MAXVAL(ABS(kinetic_residual + MATMUL(CONJG(TRANSPOSE(overlap)), MATMUL(atomic%hard%d, overlap)) - &
                            exact_operator)), 'Reduced hard D minus T plus closure residual equals the explicit kinetic pullback')
      mixed = MATMUL(CONJG(TRANSPOSE(delta_overlap)), overlap)
      exact_operator = -mixed - CONJG(TRANSPOSE(mixed)) + &
                       MATMUL(CONJG(TRANSPOSE(overlap)), &
                              MATMUL(atomic%difference_overlap + atomic%wave_overlap + atomic%metric, overlap))
      CALL check(MAXVAL(ABS(metric_residual + MATMUL(CONJG(TRANSPOSE(overlap)), MATMUL(atomic%metric, overlap)) - &
                            exact_operator)), 'Original q metric is preserved with finite local closure residual')
      IF (MAXVAL(ABS(kinetic_residual)) <= 1.e-6_dp) ERROR STOP 'Finite AO closure residual was removed'
      frame%atom_local = .TRUE.
      frame%cell = cell
      frame%reduced_k = reduced_k
      ALLOCATE (frame%atomic_cache(1), frame%bases(1), frame%positions(3, 1), &
                frame%center_atoms(1), frame%center_kinds(1), frame%projector_first(1), frame%projector_last(1), &
                frame%ao_first(1), frame%ao_last(1))
      ALLOCATE (frame%coefficients(np, 2), frame%q(np, np))
      ALLOCATE (frame%images, SOURCE=images)
      frame%atomic_cache(1) = atomic
      frame%bases(1)%gto_basis_set => basis
      frame%positions(:, 1) = center
      frame%center_atoms = 1
      frame%center_kinds = 1
      frame%projector_first = 1
      frame%projector_last = np
      frame%ao_first = 1
      frame%ao_last = 2
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, center, cell, images, reduced_k, frame%coefficients)
      frame%q(:, :) = CMPLX(atomic%wave_overlap + atomic%metric, 0.0_dp, dp)
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric)
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%difference, center, center, cell, images, reduced_k, &
                                         delta_overlap, kinetic=delta_kinetic)
      mixed = MATMUL(CONJG(TRANSPOSE(delta_kinetic)), frame%coefficients)
      exact_operator = -mixed - CONJG(TRANSPOSE(mixed)) + &
                       MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(atomic%difference_kinetic, frame%coefficients))
      CALL check(MAXVAL(ABS(local_kinetic - exact_operator)), 'Native atomic kinetic correction preserves the finite-map remainder')
      mixed = MATMUL(CONJG(TRANSPOSE(delta_overlap)), frame%coefficients)
      exact_operator = -mixed - CONJG(TRANSPOSE(mixed)) + &
                       MATMUL(CONJG(TRANSPOSE(frame%coefficients)), &
                              MATMUL(atomic%difference_overlap + frame%q, frame%coefficients))
      CALL check(MAXVAL(ABS(local_metric - exact_operator)), 'Native atomic metric correction retains the supplied original q')
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric, &
                                           local_kinetic_response, local_metric_response, &
                                           RESHAPE(dcenter, [3, 1]), 0.0_dp*cell, 0.0_dp*reduced_k)
      CALL check(MAXVAL(ABS(local_kinetic_response)) + MAXVAL(ABS(local_metric_response)), &
                 'Rigid translation leaves atom-local kinetic and metric corrections unchanged', 0.0_dp)
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, center, cell, images, reduced_k, &
                                         coefficient_overlap, coefficient_response, dcenter, dcenter, dc, dk)
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric, &
                                           local_kinetic_response, local_metric_response, &
                                           RESHAPE(dcenter, [3, 1]), dc, dk, coefficient_response)
      local_samples(:, :, 1) = local_kinetic_response
      metric_samples(:, :, 1) = local_metric_response
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric, &
                                           local_kinetic_response, local_metric_response, &
                                           RESHAPE(dcenter, [3, 1]), dc, dk)
      CALL check(MAXVAL(ABS(local_kinetic_response - local_samples(:, :, 1))) + &
                 MAXVAL(ABS(local_metric_response - metric_samples(:, :, 1))), &
                 'Reused coefficients preserve nonzero lattice and Bloch operator responses', 0.0_dp)
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         shifted_frame = frame
         shifted_frame%positions(:, 1) = center + delta*dcenter
         shifted_frame%cell = cell + delta*dc
         shifted_frame%reduced_k = reduced_k + delta*dk
         CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, shifted_frame%positions(:, 1), &
                                            shifted_frame%positions(:, 1), shifted_frame%cell, images, &
                                            shifted_frame%reduced_k, shifted_frame%coefficients)
         CALL qs_upf_inverse_atomic_operators(shifted_frame, shifted_frame%q, local_kinetic, local_metric)
         local_samples(:, :, side) = local_kinetic
         metric_samples(:, :, side) = local_metric
      END DO
      CALL check(MAXVAL(ABS((local_samples(:, :, 2) - local_samples(:, :, 1))/(2.0_dp*step) - &
                            local_kinetic_response)), 'Nonzero lattice and Bloch kinetic response after rigid motion', 3.e-9_dp)
      CALL check(MAXVAL(ABS((metric_samples(:, :, 2) - metric_samples(:, :, 1))/(2.0_dp*step) - &
                            local_metric_response)), 'Nonzero lattice and Bloch metric response after rigid motion', 3.e-9_dp)
      ! A second Gaussian center without a projector tests relative motion independently of lattice motion.
      DEALLOCATE (frame%bases, frame%positions, frame%ao_first, frame%ao_last, frame%coefficients)
      ALLOCATE (frame%bases(2), frame%positions(3, 2), frame%ao_first(2), frame%ao_last(2), frame%coefficients(np, 4))
      frame%bases(1)%gto_basis_set => basis
      frame%bases(2)%gto_basis_set => basis
      frame%positions(:, 1) = center
      frame%positions(:, 2) = ao_center
      frame%ao_first(:) = [1, 3]
      frame%ao_last(:) = [2, 4]
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, center, cell, images, reduced_k, &
                                         frame%coefficients(:, 1:2))
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, ao_center, cell, images, reduced_k, &
                                         frame%coefficients(:, 3:4))
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric, &
                                           local_kinetic_response, local_metric_response, &
                                           SPREAD(dcenter, 2, 2), 0.0_dp*cell, 0.0_dp*reduced_k)
      CALL check(MAXVAL(ABS(local_kinetic_response)) + MAXVAL(ABS(local_metric_response)), &
                 'Common translation with a separate Gaussian center', 0.0_dp)
      CALL qs_upf_inverse_atomic_operators(frame, frame%q, local_kinetic, local_metric, &
                                           local_kinetic_response, local_metric_response, &
                                           RESHAPE([dcenter, dao], [3, 2]), 0.0_dp*cell, 0.0_dp*reduced_k)
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         shifted_frame = frame
         shifted_frame%positions(:, 1) = center + delta*dcenter
         shifted_frame%positions(:, 2) = ao_center + delta*dao
         CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, shifted_frame%positions(:, 1), &
                                            shifted_frame%positions(:, 1), cell, images, reduced_k, &
                                            shifted_frame%coefficients(:, 1:2))
         CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, shifted_frame%positions(:, 1), &
                                            shifted_frame%positions(:, 2), cell, images, reduced_k, &
                                            shifted_frame%coefficients(:, 3:4))
         CALL qs_upf_inverse_atomic_operators(shifted_frame, shifted_frame%q, local_kinetic, local_metric)
         local_samples(:, :, side) = local_kinetic(3:4, 3:4)
         metric_samples(:, :, side) = local_metric(3:4, 3:4)
      END DO
      CALL check(MAXVAL(ABS((local_samples(:, :, 2) - local_samples(:, :, 1))/(2.0_dp*step) - &
                            local_kinetic_response(3:4, 3:4))), 'Relative Gaussian-center kinetic response', 3.e-9_dp)
      CALL check(MAXVAL(ABS((metric_samples(:, :, 2) - metric_samples(:, :, 1))/(2.0_dp*step) - &
                            local_metric_response(3:4, 3:4))), 'Relative Gaussian-center metric response', 3.e-9_dp)
      CALL qs_upf_inverse_atomic_overlap(basis, atomic%hard, center, ao_center, cell, images, -reduced_k, samples(:, :, 1))
      CALL check(MAXVAL(ABS(samples(:, :, 1) - CONJG(overlap))), 'Atomic hard projector time reversal')
      CALL check_nc_atomic_coupling(pot, basis, frame%q, comm)
      CALL deallocate_gto_basis_set(basis)
      pot%pseudo_type = "NC"
      pot%is_ultrasoft = .FALSE.
      CALL upf_inverse_atomic_init(pot, 1, atomic, info)
      IF (info /= 0 .OR. .NOT. atomic%inverse%ready) ERROR STOP 'NC atomic inverse factorization failed'
      ! Compact storage may remove only an exactly zero radial suffix.
      ir = SIZE(atomic%hard%r)
      IF (ir > SIZE(original%r)) ERROR STOP 'NC projector gained radial quadrature points'
      CALL check(MAXVAL(ABS(atomic%hard%r - original%r(:ir))), 'Original NC radial quadrature is retained', 0.0_dp)
      IF (ir < SIZE(original%r)) THEN
         CALL check(MAXVAL(ABS(original%weighted_beta(ir + 1:, :))), 'Omitted NC quadrature rows are exactly zero', 0.0_dp)
      END IF
      CALL check(MAXVAL(ABS(atomic%hard%weighted_beta - original%weighted_beta(:ir, :))) + &
                 MAXVAL(ABS(atomic%hard%d - original%d)) + MAXVAL(ABS(atomic%kinetic)) + MAXVAL(ABS(atomic%metric)), &
                 'Atomic inverse reduces exactly to original NC projectors', 0.0_dp)
   END SUBROUTINE check_atomic_projectors

! **************************************************************************************************
!> \brief Mixed NC projectors retain their overlap with a neighboring periodic reconstruction.
!> \param pot Original scalar dataset.
!> \param basis Original Gaussian basis.
!> \param metric Original inverse normalization metric.
!> \param comm Native control communicator.
! **************************************************************************************************
   SUBROUTINE check_nc_atomic_coupling(pot, basis, metric, comm)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(gto_basis_set_type), POINTER                  :: basis
      COMPLEX(dp), INTENT(IN)                            :: metric(:, :)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm

      COMPLEX(dp), ALLOCATABLE :: beta(:, :), chi(:, :), correction(:, :), density(:, :), &
         dw(:, :), gradient(:, :, :), op(:, :), original(:, :), projection(:, :), &
         projection_response(:, :), samples(:, :, :), soft(:, :)
      INTEGER                                            :: i, images(3, 3), info, ir, j, np, &
                                                            npoint, row, rule, side
      REAL(dp)                                           :: atom_response(3, 2), dc(3, 3), &
                                                            derivative, dk(3), empty_points(3, 0), &
                                                            empty_weights(0), energies(2), k(3), &
                                                            shift
      REAL(dp), ALLOCATABLE                              :: points(:, :), radial_weights(:), &
                                                            weights(:)
      TYPE(atomic_kind_type), TARGET                     :: atomic_kinds(2)
      TYPE(cell_type)                                    :: cell, shifted_cell
      TYPE(particle_type)                                :: atoms(2)
      TYPE(qs_kind_type)                                 :: kinds(2)
      TYPE(qs_upf_inverse_type)                          :: frame, shifted
      TYPE(qs_uspp_type)                                 :: uspp

      np = SIZE(metric, 1)
      DO i = 1, 2
         atomic_kinds(i)%kind_number = i
         atoms(i)%atomic_kind => atomic_kinds(i)
         CALL add_basis_set_to_container(kinds(i)%basis_sets, basis, 'ORB')
         ALLOCATE (kinds(i)%sgp_potential)
         ALLOCATE (kinds(i)%sgp_potential%upf_data, SOURCE=pot)
         CALL upf_projector_init(pot, 3, kinds(i)%sgp_potential%upf_projectors)
      END DO
      ASSOCIATE (nc => kinds(2)%sgp_potential%upf_data)
         nc%pseudo_type = 'NC'
         nc%is_ultrasoft = .FALSE.
         nc%qij = 0.0_dp
         DEALLOCATE (nc%partial_waves)
      END ASSOCIATE
      ALLOCATE (uspp%center_atoms(1), uspp%center_kinds(1), uspp%augmentation(2))
      uspp%center_atoms = 1
      uspp%center_kinds = 1
      ALLOCATE (uspp%augmentation(1)%q, SOURCE=REAL(metric, dp))
      cell%hmat = 0.0_dp
      DO i = 1, 3
         cell%hmat(i, i) = 3.6_dp + 0.2_dp*i
      END DO
      cell%perd = 1
      atoms(1)%r = [0.2_dp, -0.1_dp, 0.3_dp]
      atoms(2)%r = atoms(1)%r + [3.4_dp, 0.3_dp, 0.1_dp]
      images = 0
      images(1, :) = [-1, 0, 1]
      k = [0.23_dp, -0.17_dp, 0.11_dp]
      dk = [0.004_dp, -0.002_dp, 0.003_dp]
      dc = RESHAPE([(0.002_dp*i, i=1, 9)], [3, 3])
      atom_response(:, 1) = [0.01_dp, -0.02_dp, 0.03_dp]
      atom_response(:, 2) = [-0.02_dp, 0.03_dp, 0.01_dp]
      CALL qs_upf_inverse_prepare(kinds, atoms, cell, uspp, empty_points, empty_weights, images, k, &
                                  comm, frame, info, atom_local=.TRUE., store_fields=.FALSE.)
      IF (info /= 0) ERROR STOP 'Mixed NC atomic frame rejected'
      ALLOCATE (original(np, 4), dw(2*np, 4), samples(2*np, 4, 2), density(4, 4), op(4, 4))
      DO i = 1, 2
         CALL qs_upf_inverse_atomic_overlap(basis, frame%atomic_cache(2)%hard, atoms(2)%r, atoms(i)%r, &
                                            cell%hmat, images, k, original(:, 2*i - 1:2*i))
      END DO
      IF (MAXVAL(ABS(original - frame%coefficients(np + 1:, :))) < 1.e-6_dp) ERROR STOP 'NC coupling not exercised'
      rule = get_number_of_lebedev_grid(n=kinds(1)%ngrid_ang)
      npoint = SIZE(pot%r)*SIZE(lebedev_grid(rule)%w)
      ALLOCATE (points(3, npoint), weights(npoint), beta(npoint, np), chi(npoint, 4), soft(npoint, 4), &
                gradient(npoint, 4, 3), correction(np, 4))
      ALLOCATE (radial_weights, SOURCE=upf_radial_weights(pot)*pot%r**2)
      row = 0
      DO ir = 1, SIZE(pot%r)
         DO j = 1, SIZE(lebedev_grid(rule)%w)
            row = row + 1
            points(:, row) = atoms(1)%r + pot%r(ir)*lebedev_grid(rule)%r(:, j)
            weights(row) = radial_weights(ir)*fourpi*lebedev_grid(rule)%w(j)
         END DO
      END DO
      CALL upf_radial_fields_periodic(frame%beta_cache(2), points, atoms(2)%r, cell%hmat, images, k, beta)
      DO i = 1, 2
         CALL gaussian_basis_fields_periodic(basis, points, atoms(i)%r, cell%hmat, images, k, chi(:, 2*i - 1:2*i))
      END DO
      CALL qs_upf_inverse_evaluate(frame, points, soft, gradient)
      CALL upf_inverse_pair(beta, chi - soft, weights, correction)
      CALL check(MAXVAL(ABS(original - frame%coefficients(np + 1:, :) - correction)), &
                 'NC bra agrees with the reconstructed-orbital difference integral')
      CALL qs_upf_inverse_response(frame, empty_points, atom_response, dc, dk, empty_weights, dw)
      ALLOCATE (projection(2*np, 4), projection_response(2*np, 4))
      CALL qs_upf_inverse_soft_projectors(frame, kinds, projection, projection_response, dw, &
                                          atom_response=atom_response, cell_response=dc, reduced_k_response=dk)
      CALL check(MAXVAL(ABS(projection - frame%coefficients)), 'Original soft-projector identity including NC coupling')
      CALL check(MAXVAL(ABS(projection_response - dw)), 'Original soft-projector joint response including NC coupling')
      shifted = frame
      shifted%coefficients(:np, :) = 1.03_dp*frame%coefficients(:np, :)
      CALL qs_upf_inverse_soft_projectors(shifted, kinds, projection)
      CALL check(MAXVAL(ABS(projection(np + 1:, :) - frame%coefficients(np + 1:, :) + 0.03_dp*correction)), &
                 'NC soft projection retains the supplied reconstruction coefficients')
      IF (MAXVAL(ABS(projection(:np, :) - shifted%coefficients(:np, :))) < 1.e-6_dp) THEN
         ERROR STOP 'Soft-projector reconstruction residual was not exercised'
      END IF
      DO j = 1, 4
         DO i = 1, 4
            density(i, j) = CMPLX(0.1_dp*COS(REAL(i - j, dp)), 0.05_dp*SIN(REAL(i - j, dp)), dp)
         END DO
         density(j, j) = density(j, j) + 0.8_dp
      END DO
      derivative = 2.0_dp*REAL(SUM(CONJG(dw(np + 1:, :))* &
                                   MATMUL(frame%atomic_cache(2)%hard%d, &
                                          MATMUL(frame%coefficients(np + 1:, :), density))), dp)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         DO i = 1, 2
            atoms(i)%r = frame%positions(:, i) + shift*atom_response(:, i)
         END DO
         shifted_cell = cell
         shifted_cell%hmat = cell%hmat + shift*dc
         CALL qs_upf_inverse_prepare(kinds, atoms, shifted_cell, uspp, empty_points, empty_weights, images, k + shift*dk, &
                                     comm, shifted, info, atom_local=.TRUE., store_fields=.FALSE.)
         IF (info /= 0) ERROR STOP 'Displaced mixed NC atomic frame rejected'
         samples(:, :, side) = shifted%coefficients
         op(:, :) = MATMUL(CONJG(TRANSPOSE(shifted%coefficients(np + 1:, :))), &
                           MATMUL(frame%atomic_cache(2)%hard%d, shifted%coefficients(np + 1:, :)))
         energies(side) = REAL(SUM(density*TRANSPOSE(op)), dp)
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 1))/(2.0_dp*step) - dw)), &
                 'Mixed NC atomic/cell/Bloch coefficient response', 3.e-9_dp)
      CALL check(ABS((energies(2) - energies(1))/(2.0_dp*step) - derivative), &
                 'Both transformed NC nonlocal factors contribute to the geometry derivative', 3.e-9_dp)
      DO i = 1, 2
         atoms(i)%r = frame%positions(:, i)
      END DO
      CALL qs_upf_inverse_prepare(kinds, atoms, cell, uspp, empty_points, empty_weights, images, -k, &
                                  comm, shifted, info, atom_local=.TRUE., store_fields=.FALSE.)
      IF (info /= 0) ERROR STOP 'Time-reversed mixed NC frame rejected'
      CALL check(MAXVAL(ABS(shifted%coefficients - CONJG(frame%coefficients))), 'Mixed NC time reversal')
      kinds(2)%sgp_potential%upf_data = pot
      DEALLOCATE (uspp%center_atoms, uspp%center_kinds)
      ALLOCATE (uspp%center_atoms, SOURCE=[1, 2])
      ALLOCATE (uspp%center_kinds, SOURCE=[1, 2])
      ALLOCATE (uspp%augmentation(2)%q, SOURCE=REAL(metric, dp))
      CALL qs_upf_inverse_prepare(kinds, atoms, cell, uspp, empty_points, empty_weights, images, k, &
                                  comm, shifted, info, atom_local=.TRUE., store_fields=.FALSE.)
      IF (info /= -2) ERROR STOP 'Active reconstruction overlap was accepted'
      DO i = 1, 2
         DEALLOCATE (kinds(i)%sgp_potential)
      END DO
   END SUBROUTINE check_nc_atomic_coupling

! **************************************************************************************************
!> \brief Independent kinetic augmentation, noncompact PS support and its Cartesian response.
! **************************************************************************************************
   SUBROUTINE check_kinetic_fields()
      INTEGER, PARAMETER                                 :: n = 9, nr = 9

      COMPLEX(dp)                                        :: ao(2, 2), ao_direction(2, 2), &
                                                            coefficients(n, 2), dc(n, 2), &
                                                            form(n, n), matrix(2, 2), &
                                                            raw_form(n, n)
      INTEGER                                            :: axis, i, image, j, l, pair, point, side
      INTEGER(int_8)                                     :: partial_budget
      REAL(dp) :: atoms_response(3, 1), cell(3, 3), cell_response(3, 3), charge_gradient(3, 3), &
         charge_gradient_response(3, 3), charge_gradient_samples(3, 3, 2), d(3, n), delta, &
         density(3), energy_samples(2), expected, gcache(3, 2), gradient(n, n, 3), &
         gradient_samples(n, n, 3, 2), hard_value(n), hessian(n, n, 3, 3), kernel(n, n), p(3, n), &
         points(3, 3), points_response(3, 3), position(3), potential(3), reference(3), &
         response(3), samples(n, n, 2), shifted(3), soft_value(n), value(n), vg(3, 3), weights(3)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(qs_upf_inverse_augmentation_type)             :: augmentation
      TYPE(qs_upf_inverse_type)                          :: frame
      TYPE(upf_inverse_kinetic_type)                     :: kinetic, kinetics(2)
      TYPE(upf_projector_type)                           :: projectors

      pot%number_of_proj = 3
      ALLOCATE (pot%r(nr), pot%rab(nr), pot%lbeta(3), pot%partial_waves)
      ALLOCATE (pot%partial_waves%ae_wfc(nr, 3), pot%partial_waves%ps_wfc(nr, 3), &
                pot%partial_waves%angular_momenta(3))
      pot%lbeta(:) = [0, 1, 2]
      pot%partial_waves%angular_momenta(:) = pot%lbeta
      pot%r(:) = [(0.25_dp*REAL(i - 1, dp), i=1, nr)]
      pot%rab = 0.25_dp
      DO j = 1, 3
         DO i = 1, nr
            pot%partial_waves%ps_wfc(i, j) = pot%r(i)**j*(1.0_dp + 0.1_dp*pot%r(i)**2 - 0.01_dp*pot%r(i)**4)
            delta = 0.0_dp
            IF (pot%r(i) < 1.5_dp) delta = 0.2_dp*pot%r(i)**j*(1.0_dp - (pot%r(i)/1.5_dp)**2)**3
            pot%partial_waves%ae_wfc(i, j) = pot%partial_waves%ps_wfc(i, j) + delta
         END DO
      END DO
      CALL upf_inverse_kinetic_init(pot, kinetic)
      CALL upf_radial_fields_evaluate(kinetic%pseudo, [2.0_dp, 0.0_dp, 0.0_dp], value)
      CALL check(ABS(value(1) - 1.24_dp/SQRT(4.0_dp*pi)), 'Noncompact original PS endpoint retained')
      DO point = 1, 4
         SELECT CASE (point)
         CASE (1)
            position = 0.0_dp
         CASE (2)
            position = [0.4_dp, 0.0_dp, 0.0_dp]
         CASE (3)
            position = [0.3_dp, -0.2_dp, 0.7_dp]
         CASE (4)
            position = [1.45_dp, 0.0_dp, 0.0_dp]
         END SELECT
         CALL upf_inverse_kinetic_evaluate(kinetic, position, kernel, gradient)
         CALL upf_radial_fields_evaluate(kinetic%pseudo, position, value, p)
         CALL upf_radial_fields_evaluate(kinetic%delta, position, value, d)
         DO j = 1, n
            DO i = 1, n
               delta = 0.5_dp*(DOT_PRODUCT(p(:, i) + d(:, i), p(:, j) + d(:, j)) - DOT_PRODUCT(p(:, i), p(:, j)))
               CALL check(ABS(kernel(i, j) - delta), 'Original AE minus PS kinetic products')
            END DO
         END DO
         DO axis = 1, 3
            DO side = 1, 2
               position(axis) = position(axis) + REAL(2*side - 3, dp)*step
               CALL upf_inverse_kinetic_evaluate(kinetic, position, samples(:, :, side))
               position(axis) = position(axis) - REAL(2*side - 3, dp)*step
            END DO
            CALL check(MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 1))/(2.0_dp*step) - gradient(:, :, axis))), &
                       'Independent kinetic augmentation Cartesian derivative', 3.e-8_dp)
         END DO
         CALL upf_inverse_density_evaluate(kinetic, position, kernel, gradient, hessian)
         CALL upf_radial_fields_evaluate(kinetic%pseudo, position, soft_value)
         CALL upf_radial_fields_evaluate(kinetic%delta, position, hard_value)
         hard_value = hard_value + soft_value
         DO j = 1, n
            DO i = 1, n
               CALL check(ABS(kernel(i, j) - hard_value(i)*hard_value(j) + soft_value(i)*soft_value(j)), &
                          'Hard minus soft density product kernel')
            END DO
         END DO
         DO axis = 1, 3
            DO side = 1, 2
               shifted = position
               shifted(axis) = shifted(axis) + REAL(2*side - 3, dp)*step
               CALL upf_inverse_density_evaluate(kinetic, shifted, samples(:, :, side), gradient_samples(:, :, :, side))
            END DO
            CALL check(MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 1))/(2.0_dp*step) - gradient(:, :, axis))), &
                       'Hard minus soft density kernel Cartesian derivative', 3.e-8_dp)
            CALL check(MAXVAL(ABS((gradient_samples(:, :, :, 2) - gradient_samples(:, :, :, 1))/(2.0_dp*step) - &
                                  hessian(:, :, :, axis))), 'Hard minus soft density kernel Cartesian Hessian', 3.e-8_dp)
         END DO
         CALL upf_inverse_density_evaluate(kinetic, position, samples(:, :, 1), hessian=hessian)
         CALL check(MAXVAL(ABS(samples(:, :, 1) - kernel)), 'Density kernel with Hessian only')
      END DO
      CALL upf_inverse_density_evaluate(kinetic, [4.0_dp, 0.0_dp, 0.0_dp], kernel, gradient, hessian)
      CALL check(MAXVAL(ABS(kernel)) + MAXVAL(ABS(gradient)) + MAXVAL(ABS(hessian)), &
                 'Compact density difference outside PS table', 0.0_dp)
      CALL upf_inverse_kinetic_evaluate(kinetic, [4.0_dp, 0.0_dp, 0.0_dp], kernel, gradient)
      CALL check(MAXVAL(ABS(kernel)) + MAXVAL(ABS(gradient)), 'Compact kinetic difference outside PS table', 0.0_dp)
      ALLOCATE (frame%coefficients(n, 2), frame%positions(3, 1), &
                frame%center_atoms(1), frame%projector_first(1), frame%projector_last(1))
      frame%center_atoms = 1
      frame%projector_first = 1
      frame%projector_last = n
      frame%positions = 0.0_dp
      DO j = 1, 2
         DO i = 1, n
            coefficients(i, j) = CMPLX(0.02_dp*REAL(i + j, dp), -0.01_dp*REAL(i - j, dp), dp)
            dc(i, j) = CMPLX(0.003_dp*REAL(i + 2*j, dp), 0.002_dp*REAL(2*i - j, dp), dp)
         END DO
      END DO
      frame%coefficients(:, :) = coefficients
      ao = RESHAPE([CMPLX(1.0_dp, 0.0_dp, dp), CMPLX(0.02_dp, -0.03_dp, dp), &
                    CMPLX(0.02_dp, 0.03_dp, dp), CMPLX(0.7_dp, 0.0_dp, dp)], [2, 2])
      ao_direction = RESHAPE([CMPLX(0.01_dp, 0.0_dp, dp), CMPLX(-0.02_dp, 0.03_dp, dp), &
                              CMPLX(-0.02_dp, -0.03_dp, dp), CMPLX(-0.04_dp, 0.0_dp, dp)], [2, 2])
      points(:, 1) = [0.2_dp, -0.1_dp, 0.3_dp]
      points(:, 2) = [0.5_dp, 0.2_dp, -0.4_dp]
      points(:, 3) = [1.3_dp, 0.0_dp, 0.0_dp]
      weights = [0.3_dp, 0.4_dp, 0.2_dp]
      potential = [0.7_dp, -0.3_dp, 1.1_dp]
      CALL qs_upf_inverse_kinetic_center(frame, kinetic, 1, points, ao, density)
      CALL qs_upf_inverse_kinetic_integrate(frame, kinetic, 1, points, weights, potential, matrix)
      CALL check(ABS(SUM(weights*potential*density) - REAL(SUM(ao*CONJG(matrix)), dp)), 'Inverse kinetic AO adjoint')
      expected = REAL(SUM(ao_direction*CONJG(matrix)), dp)
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         CALL qs_upf_inverse_kinetic_center(frame, kinetic, 1, points, ao + delta*ao_direction, shifted)
         energy_samples(side) = SUM(weights*potential*shifted)
      END DO
      CALL check(ABS((energy_samples(2) - energy_samples(1))/(2.0_dp*step) - expected), 'Inverse kinetic AO variation', 3.e-9_dp)
      points_response = 0.02_dp - 0.01_dp*points
      atoms_response(:, 1) = [0.01_dp, -0.02_dp, 0.03_dp]
      CALL qs_upf_inverse_kinetic_center(frame, kinetic, 1, points, ao, density, response, &
                                         points_response, atoms_response, dc)
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         frame%coefficients(:, :) = coefficients + delta*dc
         frame%positions(:, :) = delta*atoms_response
         CALL qs_upf_inverse_kinetic_center(frame, kinetic, 1, points + delta*points_response, ao, shifted)
         energy_samples(side) = SUM(weights*potential*shifted)
      END DO
      CALL check(ABS((energy_samples(2) - energy_samples(1))/(2.0_dp*step) - SUM(weights*potential*response)), &
                 'Inverse kinetic center point and coefficient response', 3.e-8_dp)
      CALL qs_upf_inverse_kinetic_integrate(frame, kinetic, 1, points(:, :0), weights(:0), potential(:0), matrix)
      CALL check(MAXVAL(ABS(matrix)), 'Empty kinetic point batch', 0.0_dp)
      ALLOCATE (frame%center_kinds(1), frame%images(3, 4))
      frame%center_kinds = 1
      frame%images = 0
      frame%images(1, :) = [-1, 0, 1, 8]
      frame%inverse%ready = .TRUE.
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = 0.9_dp
      END DO
      cell_response = RESHAPE([(0.001_dp*REAL(i, dp), i=1, 9)], [3, 3])
      frame%cell = cell
      frame%coefficients(:, :) = coefficients
      frame%positions = 0.0_dp
      kinetics(1) = kinetic
      CALL qs_upf_inverse_kinetic_collocate(frame, kinetics, points, ao, density, response, &
                                            points_response, atoms_response, cell_response, dc)
      CALL qs_upf_inverse_kinetic_operator(frame, kinetics, points, weights, potential, matrix)
      CALL check(ABS(SUM(weights*potential*density) - REAL(SUM(ao*CONJG(matrix)), dp)), 'Periodic kinetic AO adjoint')
      reference = 0.0_dp
      DO image = 1, SIZE(frame%images, 2)
         position = MATMUL(cell, REAL(frame%images(:, image), dp))
         CALL qs_upf_inverse_kinetic_center(frame, kinetic, 1, points - SPREAD(position, 2, 3), ao, shifted)
         reference = reference + shifted
      END DO
      CALL check(MAXVAL(ABS(density - reference)), 'Periodic kinetic home image sum')
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         frame%coefficients(:, :) = coefficients + delta*dc
         frame%positions(:, :) = delta*atoms_response
         frame%cell = cell + delta*cell_response
         CALL qs_upf_inverse_kinetic_collocate(frame, kinetics, points + delta*points_response, ao, shifted)
         energy_samples(side) = SUM(weights*potential*shifted)
      END DO
      CALL check(ABS((energy_samples(2) - energy_samples(1))/(2.0_dp*step) - SUM(weights*potential*response)), &
                 'Periodic kinetic image cell and coefficient response', 3.e-8_dp)
      frame%center_kinds = 2
      CALL qs_upf_inverse_kinetic_collocate(frame, kinetics, points, ao, density)
      CALL qs_upf_inverse_kinetic_operator(frame, kinetics, points, weights, potential, matrix)
      CALL check(MAXVAL(ABS(density)) + MAXVAL(ABS(matrix)), 'Zero NC kinetic augmentation', 0.0_dp)
      ! Independent compensation functions deliberately differ from the reference-wave products.
      ALLOCATE (pot%beta(nr, 3), pot%dion(3, 3), pot%qijl(nr, 6, 0:4), augmentation%kinds(2))
      pot%beta = 0.0_dp
      pot%dion = 0.0_dp
      pot%qijl = 0.0_dp
      DO i = 1, nr
         IF (pot%r(i) >= 1.75_dp) CYCLE
         DO l = 0, 4
            DO pair = 1, 6
               pot%qijl(i, pair, l) = 0.01_dp*REAL(pair, dp)*pot%r(i)**(l + 2)*(1 - (pot%r(i)/1.75_dp)**2)**3
            END DO
         END DO
      END DO
      CALL upf_projector_init(pot, 2, projectors)
      CALL uspp_augmentation_init(pot, projectors, augmentation%kinds(1))
      gcache(:, 1) = [1.0_dp, 0.0_dp, 0.0_dp]
      gcache(:, 2) = [0.0_dp, 1.0_dp, 0.0_dp]
      position = [0.3_dp, -0.2_dp, 0.7_dp]
      CALL uspp_augmentation_prepare_fourier(augmentation%kinds(1), gcache)
      IF (.NOT. ALLOCATED(augmentation%kinds(1)%fourier_form)) ERROR STOP 'Missing Fourier form cache'
      CALL uspp_augmentation_fourier(augmentation%kinds(1), gcache(:, 1), position, 3.0_dp, raw_form)
      CALL uspp_augmentation_fourier(augmentation%kinds(1), gcache(:, 1), position, 3.0_dp, form, grid_index=1)
      CALL check(MAXVAL(ABS(form - raw_form)), 'Cached Fourier form factor and phase', 1.e-15_dp)
      CALL uspp_augmentation_fourier(augmentation%kinds(1), gcache(:, 2), position, 3.0_dp, raw_form)
      CALL uspp_augmentation_fourier(augmentation%kinds(1), gcache(:, 2), position, 3.0_dp, form, grid_index=1)
      CALL check(MAXVAL(ABS(form - raw_form)), 'Uncached Fourier vector with the same norm', 1.e-15_dp)
      CALL uspp_augmentation_prepare_fourier(augmentation%kinds(1), gcache(:, 2:1:-1))
      CALL uspp_augmentation_fourier(augmentation%kinds(1), gcache(:, 2), position, 3.0_dp, form, grid_index=1)
      CALL check(MAXVAL(ABS(form - raw_form)), 'Fourier cache refreshed after reordering', 1.e-15_dp)
      ASSOCIATE (KIND => augmentation%kinds(1))
         partial_budget = (INT(SIZE(gcache), int_8) + SIZE(kind%fourier_norm) + &
                           SIZE(kind%fourier_radial) + SIZE(kind%fourier_next))*STORAGE_SIZE(0.0_dp)/8 + &
                          INT(SIZE(kind%fourier_map), int_8)*STORAGE_SIZE(0)/8 + &
                          INT(SIZE(form), int_8)*STORAGE_SIZE(form)/8
         CALL uspp_augmentation_prepare_fourier(kind, gcache, max_bytes=partial_budget)
         IF (.NOT. ALLOCATED(kind%fourier_form)) ERROR STOP 'Missing partial Fourier form cache'
         IF (SIZE(kind%fourier_form, 3) /= 1) ERROR STOP 'Unexpected partial Fourier cache size'
         DO i = 1, SIZE(gcache, 2)
            CALL uspp_augmentation_fourier(kind, gcache(:, i), position, 3.0_dp, raw_form)
            CALL uspp_augmentation_fourier(kind, gcache(:, i), position, 3.0_dp, form, grid_index=i)
            CALL check(MAXVAL(ABS(form - raw_form)), 'Fourier forms within and outside the cache', 1.e-15_dp)
         END DO
      END ASSOCIATE
      CALL uspp_augmentation_prepare_realspace(pot, augmentation%kinds(1))
      frame%center_kinds = 1
      frame%coefficients(:, :) = coefficients
      frame%positions = 0.0_dp
      frame%cell = cell
      vg = RESHAPE([(0.01_dp*REAL(i - 5, dp), i=1, 9)], [3, 3])
      CALL qs_upf_inverse_paw_collocate(frame, kinetics, augmentation, points, ao, density, charge_gradient, &
                                        response, charge_gradient_response, points_response, atoms_response, cell_response, dc)
      CALL qs_upf_inverse_paw_operator(frame, kinetics, augmentation, points, weights, potential, vg, matrix)
      CALL check(ABS(SUM(weights*(potential*density + SUM(vg*charge_gradient, DIM=2))) - REAL(SUM(ao*CONJG(matrix)), dp)), &
                 'PAW reconstructed charge and gradient AO adjoint')
      DO side = 1, 2
         delta = REAL(2*side - 3, dp)*step
         frame%coefficients(:, :) = coefficients + delta*dc
         frame%positions(:, :) = delta*atoms_response
         frame%cell = cell + delta*cell_response
         CALL qs_upf_inverse_paw_collocate(frame, kinetics, augmentation, points + delta*points_response, ao, &
                                           shifted, charge_gradient_samples(:, :, side))
         energy_samples(side) = SUM(weights*(potential*shifted + SUM(vg*charge_gradient_samples(:, :, side), DIM=2)))
      END DO
      CALL check(MAXVAL(ABS((charge_gradient_samples(:, :, 2) - charge_gradient_samples(:, :, 1))/(2*step) - &
                            charge_gradient_response)), 'PAW reconstructed density gradient geometry response', 3.e-8_dp)
      CALL check(ABS((energy_samples(2) - energy_samples(1))/(2*step) - &
                     SUM(weights*(potential*response + SUM(vg*charge_gradient_response, DIM=2)))), &
                 'PAW reconstructed density periodic image and inverse response', 3.e-8_dp)
      CALL qs_upf_inverse_paw_operator(frame, kinetics, augmentation, points(:, :0), weights(:0), potential(:0), vg(:0, :), matrix)
      CALL check(MAXVAL(ABS(matrix)), 'Empty PAW reconstruction adjoint', 0.0_dp)
      frame%center_kinds = 2
      CALL qs_upf_inverse_paw_collocate(frame, kinetics, augmentation, points, ao, density, charge_gradient)
      CALL qs_upf_inverse_paw_operator(frame, kinetics, augmentation, points, weights, potential, vg, matrix)
      CALL check(MAXVAL(ABS(density)) + MAXVAL(ABS(charge_gradient)) + MAXVAL(ABS(matrix)), &
                 'Inactive PAW kind has no reconstruction', 0.0_dp)
   END SUBROUTINE check_kinetic_fields

! **************************************************************************************************
!> \brief Native hard/soft and inverse angular legs with a deliberately nonidentity Gram matrix.
! **************************************************************************************************
   SUBROUTINE check_center_angular()
      INTEGER                                            :: ir, side
      REAL(dp) :: adjoint(6), dh(2, 2), dpnt(6), ds(2, 2), exact, hard(2, 2), hard_adjoint(2, 2), &
         monopole(2, 1), potential(2, 2), radial(2, 2), response, samples(2), shift, soft(2, 2), &
         soft_adjoint(2, 2), values(6), wr(2)
      TYPE(grid_atom_type)                               :: grid
      TYPE(harmonics_atom_type)                          :: harmonics

      grid%nr = 2
      grid%ng_sphere = 3
      ALLOCATE (grid%wa(3), harmonics%slm(3, 2))
      grid%wa = [1.1_dp, 0.7_dp, 1.4_dp]
      harmonics%slm(:, 1) = 1.0_dp/SQRT(4.0_dp*pi)
      harmonics%slm(:, 2) = [0.3_dp, -0.4_dp, 0.2_dp]
      values = [0.03_dp, -0.01_dp, 0.02_dp, 0.04_dp, 0.01_dp, -0.02_dp]
      dpnt = [0.011_dp, -0.003_dp, 0.007_dp, -0.004_dp, 0.009_dp, 0.005_dp]
      hard(:, 1) = [0.14_dp, 0.09_dp]
      hard(:, 2) = [-0.03_dp, 0.02_dp]
      soft = 0.3_dp*hard
      dh = 0.017_dp*hard
      ds = -0.023_dp*soft
      wr = [0.21_dp, 0.37_dp]
      potential(:, 1) = [0.08_dp, -0.03_dp]
      potential(:, 2) = [0.04_dp, 0.07_dp]
      CALL qs_upf_inverse_density_radial(grid, harmonics, values, radial, hard, soft)
      CALL qs_upf_inverse_density_radial(grid, harmonics, values, monopole, hard, soft)
      CALL check(MAXVAL(ABS(monopole(:, 1) - radial(:, 1))), 'monopole retains the full finite Gram map', 2.e-14_dp)
      CALL qs_upf_inverse_density_radial_adjoint(grid, harmonics, potential, adjoint, hard_adjoint, soft_adjoint)
      exact = 0.0_dp
      response = 0.0_dp
      DO ir = 1, 2
         exact = exact + wr(ir)*SUM(grid%wa*adjoint((ir - 1)*3 + 1:ir*3)*values((ir - 1)*3 + 1:ir*3)) + &
                 wr(ir)*SUM(hard_adjoint(ir, :)*hard(ir, :) + soft_adjoint(ir, :)*soft(ir, :))
         response = response + wr(ir)*SUM(grid%wa*adjoint((ir - 1)*3 + 1:ir*3)*dpnt((ir - 1)*3 + 1:ir*3)) + &
                    wr(ir)*SUM(hard_adjoint(ir, :)*dh(ir, :) + soft_adjoint(ir, :)*ds(ir, :))
      END DO
      CALL check(ABS(SUM(SPREAD(wr, 2, 2)*radial*potential) - exact), 'complete finite angular adjoint', 2.e-14_dp)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL qs_upf_inverse_density_radial(grid, harmonics, values + shift*dpnt, radial, &
                                            hard + shift*dh, soft + shift*ds)
         samples(side) = SUM(SPREAD(wr, 2, 2)*radial*potential)
      END DO
      CALL check(ABS((samples(2) - samples(1))/(2.0_dp*step) - response), 'all angular density legs', 2.e-11_dp)
      CALL qs_upf_inverse_density_radial(grid, harmonics, values, radial)
      CALL check(ABS(SUM(SPREAD(wr, 2, 2)*radial*potential) - &
                     SUM(wr*[SUM(grid%wa*adjoint(1:3)*values(1:3)), SUM(grid%wa*adjoint(4:6)*values(4:6))])), &
                 'inverse-only angular adjoint', 2.e-14_dp)
      DEALLOCATE (grid%wa, harmonics%slm)
   END SUBROUTINE check_center_angular

! **************************************************************************************************
!> \brief Residual image sums against the shell theorem, density adjoints and cell response.
! **************************************************************************************************
   SUBROUTINE check_periodic_coulomb()
      COMPLEX(dp) :: adjoint(3), background(3), cached_adjoint(3), db(3), density_g(3), &
         density_response(3), density_samples(3, 2), exact_density(3), potential_g(3)
      INTEGER                                            :: a, b, boundary, i, ix, iy, iz, j, &
                                                            mpi_rank, mpi_size, periodicity(3), &
                                                            side
      REAL(dp) :: cached_energy, cached_response, cell(3, 3), cell_gradient(3, 3), &
         center_gradient(3, 2), dcell(3, 3), dg(3, 3), displacement(3), distance, dkw(3), dvolume, &
         energy, exact, g(3, 3), kernel, kw(3), norm, pair_response, parallel_cell_gradient(3, 3), &
         parallel_center_gradient(3, 2), qa(2), qb(2), response, samples(2), shift, trace, volume
      TYPE(upf_inverse_coulomb_center_type)              :: centers(2), changed(2), derivative(2)
      TYPE(upf_inverse_coulomb_map_type), ALLOCATABLE    :: map
      TYPE(upf_inverse_coulomb_potential_type), &
         ALLOCATABLE                                     :: cached_potential(:), &
                                                            density_potential(:), potential(:)

      cell(:, 1) = [2.0_dp, 0.0_dp, 0.0_dp]
      cell(:, 2) = [0.25_dp, 1.9_dp, 0.0_dp]
      cell(:, 3) = [0.1_dp, 0.2_dp, 2.3_dp]
      dcell = 0.013_dp*cell
      volume = 2.0_dp*1.9_dp*2.3_dp
      dvolume = 0.039_dp*volume
      g(:, 1) = 0.0_dp
      g(:, 2) = pi*[1.0_dp, -0.25_dp/1.9_dp, (0.25_dp*0.2_dp/1.9_dp - 0.1_dp)/2.3_dp]
      g(:, 3) = -g(:, 2)
      dg = -0.013_dp*g
      background = [CMPLX(0.0_dp, 0.0_dp, dp), CMPLX(0.012_dp, -0.007_dp, dp), CMPLX(0.012_dp, 0.007_dp, dp)]
      db = 0.021_dp*background
      kw = 0.0_dp
      DO a = 1, 2
         ALLOCATE (centers(a)%l(1), centers(a)%indices(1), centers(a)%radii(2), centers(a)%weights(2), &
                   centers(a)%density(2, 1), centers(a)%shapes(2, 1))
         centers(a)%l(:) = [0]
         centers(a)%indices(:) = [1]
         centers(a)%radii(:) = [0.5_dp, 1.1_dp] + REAL(a - 1, dp)*0.1_dp
         centers(a)%weights(:) = [0.2_dp, 0.4_dp]
         centers(a)%density(:, :) = RESHAPE([0.7_dp, -0.15_dp]/REAL(a, dp), [2, 1])
         centers(a)%shapes(:, :) = RESHAPE([0.8_dp, 0.2_dp], [2, 1])
         centers(a)%position = REAL(a - 1, dp)*[0.7_dp, 0.4_dp, -0.3_dp]
         derivative(a) = centers(a)
         derivative(a)%radii(:) = [0.011_dp, -0.007_dp]
         derivative(a)%weights(:) = [0.003_dp, -0.001_dp]
         derivative(a)%density(:, 1) = REAL(a, dp)*[0.023_dp, -0.017_dp]
         derivative(a)%shapes(:, :) = 0.017_dp*centers(a)%shapes
         derivative(a)%position = REAL(a, dp)*[0.009_dp, -0.011_dp, 0.013_dp]
      END DO
      ALLOCATE (map)
      CALL comm%get_rank(mpi_rank)
      CALL comm%get_size(mpi_size)
      DO boundary = 1, 4
         periodicity = 0
         IF (boundary > 1) periodicity(:boundary - 1) = 1
         kw = 0.0_dp
         CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, energy, potential, adjoint, &
                                           periodicity=periodicity)
         exact = 0.0_dp
         DO a = 1, 2
            norm = SUM(centers(a)%weights*centers(a)%shapes(:, 1))
            qa = centers(a)%weights*(centers(a)%density(:, 1) - centers(a)%shapes(:, 1)* &
                                     SUM(centers(a)%weights*centers(a)%density(:, 1))/norm)
            DO b = 1, 2
               norm = SUM(centers(b)%weights*centers(b)%shapes(:, 1))
               qb = centers(b)%weights*(centers(b)%density(:, 1) - centers(b)%shapes(:, 1)* &
                                        SUM(centers(b)%weights*centers(b)%density(:, 1))/norm)
               DO iz = -3, 3
                  DO iy = -3, 3
                     DO ix = -3, 3
                        IF (ANY([ix, iy, iz]*(1 - periodicity) /= 0)) CYCLE
                        displacement = centers(a)%position - centers(b)%position - MATMUL(cell, REAL([ix, iy, iz], dp))
                        distance = SQRT(SUM(displacement**2))
                        DO i = 1, 2
                           DO j = 1, 2
                              IF (distance <= ABS(centers(a)%radii(i) - centers(b)%radii(j))) THEN
                                 kernel = 4.0_dp*pi/MAX(centers(a)%radii(i), centers(b)%radii(j))
                              ELSE IF (distance >= centers(a)%radii(i) + centers(b)%radii(j)) THEN
                                 kernel = 4.0_dp*pi/distance
                              ELSE
                                 kernel = pi/(distance*centers(a)%radii(i)*centers(b)%radii(j))* &
                                          (2.0_dp*distance*(centers(a)%radii(i) + centers(b)%radii(j)) - distance**2 - &
                                           (centers(a)%radii(i) - centers(b)%radii(j))**2)
                              END IF
                              exact = exact + 0.5_dp*qa(i)*qb(j)*kernel
                           END DO
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
         CALL check(ABS(energy - exact), "Complete periodic residual shell sum", 3.e-12_dp)
         kw(2:3) = volume*4.0_dp*pi/SUM(g(:, 2)**2)
         ! A wire kernel can have negative Fourier coefficients. Its adjoints remain unchanged.
         IF (boundary == 2) kw = -kw
         dkw = 0.065_dp*kw
         CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, energy, potential, adjoint, &
                                           response=response, center_response=derivative, cell_response=dcell, &
                                           gvecs_response=dg, volume_response=dvolume, background_response=db, &
                                           poisson_weights_response=dkw, periodicity=periodicity)
         CALL upf_inverse_coulomb_prepare(centers, cell, g, volume, map, periodicity, comm=comm)
         CALL upf_inverse_coulomb_pair_geometry(centers, map, center_gradient, cell_gradient)
         CALL upf_inverse_coulomb_pair_geometry(centers, map, parallel_center_gradient, parallel_cell_gradient, comm)
         CALL check(MAXVAL(ABS(parallel_center_gradient - center_gradient)), "Distributed pair position covector", 3.e-12_dp)
         CALL check(MAXVAL(ABS(parallel_cell_gradient - cell_gradient)), "Distributed pair cell covector", 3.e-12_dp)
         CALL upf_inverse_coulomb_pair_geometry(centers, map, parallel_center_gradient, parallel_cell_gradient, &
                                                comm, cell_derivative=.FALSE.)
         CALL check(MAXVAL(ABS(parallel_center_gradient - center_gradient)), "Pair position covector without stress", 3.e-12_dp)
         CALL check(MAXVAL(ABS(parallel_cell_gradient)), "Omitted pair cell covector", TINY(1.0_dp))
         CALL check(MAXVAL(ABS(SUM(center_gradient, DIM=2))), "Residual-pair translation covector", 3.e-12_dp)
         IF (boundary == 1) CALL check(MAXVAL(ABS(cell_gradient)), "Isolated residual-pair cell covector", 3.e-12_dp)
         CALL upf_inverse_coulomb_density(centers, cell, g, volume, density_g, map, density_response, &
                                          derivative, dg, dvolume)
         exact_density = CMPLX(0.0_dp, 0.0_dp, dp)
         DO a = 1, SIZE(centers)
            exact_density(1) = exact_density(1) + SQRT(fourpi)/volume* &
                               SUM(centers(a)%weights*centers(a)%density(:, 1))
            DO i = 2, SIZE(g, 2)
               distance = SQRT(SUM(g(:, i)**2))
               exact_density(i) = exact_density(i) + SQRT(fourpi)/volume* &
                                  EXP(CMPLX(0.0_dp, -DOT_PRODUCT(g(:, i), centers(a)%position), dp))* &
                                  SUM(centers(a)%weights*centers(a)%density(:, 1)* &
                                      SIN(distance*centers(a)%radii)/(distance*centers(a)%radii))
            END DO
         END DO
         CALL check(MAXVAL(ABS(density_g - exact_density)), "Complete signed density shell form factors", 3.e-15_dp)
         CALL check(ABS(density_g(2) - CONJG(density_g(3))), "Complete signed density Fourier conjugacy", 3.e-15_dp)
         potential_g = [CMPLX(0.017_dp, 0.0_dp, dp), CMPLX(0.023_dp, 0.031_dp, dp), CMPLX(0.023_dp, -0.031_dp, dp)]
         CALL upf_inverse_coulomb_density_adjoint(centers, cell, g, volume, potential_g, density_potential, map)
         trace = 0.0_dp
         DO a = 1, SIZE(centers)
            trace = trace + SUM(SPREAD(centers(a)%weights, 2, SIZE(centers(a)%l))* &
                                centers(a)%density*density_potential(a)%values)
         END DO
         CALL check(ABS(trace - REAL(SUM(CONJG(density_g)*potential_g), dp)), &
                    "Complete signed density local-potential transpose", 3.e-15_dp)
         DO i = 1, SIZE(potential_g)
            IF (MOD(i - 1, mpi_size) /= mpi_rank) potential_g(i) = CMPLX(0.0_dp, 0.0_dp, dp)
         END DO
         CALL upf_inverse_coulomb_density_adjoint(centers, cell, g, volume, potential_g, cached_potential, map, comm)
         DO a = 1, SIZE(centers)
            CALL check(MAXVAL(ABS(cached_potential(a)%values - density_potential(a)%values)), &
                       "Distributed signed density local-potential transpose", 3.e-15_dp)
         END DO
         CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                           cached_potential, cached_adjoint, map=map)
         CALL check(ABS(cached_energy - energy), "Cached periodic Coulomb energy", 3.e-12_dp)
         CALL check(MAXVAL(ABS(cached_adjoint - adjoint)), "Cached periodic Coulomb background adjoint", 3.e-12_dp)
         DO a = 1, SIZE(centers)
            CALL check(MAXVAL(ABS(cached_potential(a)%values - potential(a)%values)), &
                       "Cached periodic Coulomb center adjoint", 3.e-12_dp)
         END DO
         CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                           cached_potential, cached_adjoint, response=cached_response, &
                                           center_response=derivative, cell_response=dcell, gvecs_response=dg, &
                                           volume_response=dvolume, background_response=db, poisson_weights_response=dkw, &
                                           map=map, pair_geometry_response=99.0_dp)
         CALL check(ABS(cached_response - response), "Cached periodic Coulomb joint response", 3.e-12_dp)
         trace = REAL(SUM(CONJG(background)*adjoint), dp)
         DO a = 1, 2
            trace = trace + SUM(SPREAD(centers(a)%weights, 2, 1)*centers(a)%density*potential(a)%values)
         END DO
         CALL check(ABS(trace - 2.0_dp*energy), "Periodic Coulomb density and background adjoints", 3.e-12_dp)
         trace = REAL(SUM(CONJG(db)*adjoint), dp)
         DO a = 1, 2
            trace = trace + SUM(SPREAD(centers(a)%weights, 2, 1)*derivative(a)%density*potential(a)%values)
         END DO
         changed = derivative
         DO a = 1, SIZE(changed)
            changed(a)%position = 0.0_dp
            changed(a)%radii = 0.0_dp
            changed(a)%weights = 0.0_dp
            changed(a)%shapes = 0.0_dp
         END DO
         CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                           cached_potential, cached_adjoint, response=cached_response, &
                                           center_response=changed, cell_response=0.0_dp*dcell, gvecs_response=0.0_dp*dg, &
                                           volume_response=0.0_dp, background_response=db, poisson_weights_response=0.0_dp*dkw, &
                                           map=map)
         CALL check(ABS(cached_response - trace), "Cached fixed-shell density response", 3.e-12_dp)
         DO side = 1, 2
            changed = derivative
            DO a = 1, SIZE(changed)
               changed(a)%radii = 0.0_dp
            END DO
            IF (side == 1) changed(2)%position = changed(1)%position
            CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, exact, &
                                              potential, adjoint, response=trace, center_response=changed, &
                                              cell_response=REAL(side - 1, dp)*dcell, gvecs_response=REAL(side - 1, dp)*dg, &
                                              volume_response=REAL(side - 1, dp)*dvolume, background_response=db, &
                                              poisson_weights_response=dkw, periodicity=periodicity)
            CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                              cached_potential, cached_adjoint, response=cached_response, &
                                              center_response=changed, cell_response=REAL(side - 1, dp)*dcell, &
                                              gvecs_response=REAL(side - 1, dp)*dg, volume_response=REAL(side - 1, dp)*dvolume, &
                                              background_response=db, &
                                              poisson_weights_response=dkw, map=map)
            CALL check(ABS(cached_energy - exact), "Cached moving-center Coulomb energy", 3.e-12_dp)
            CALL check(ABS(cached_response - trace), "Cached moving-center Coulomb response", 3.e-12_dp)
            pair_response = REAL(side - 1, dp)*SUM(cell_gradient*dcell)
            DO a = 1, SIZE(centers)
               pair_response = pair_response + DOT_PRODUCT(center_gradient(:, a), changed(a)%position)
            END DO
            CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                              cached_potential, cached_adjoint, response=cached_response, &
                                              center_response=changed, cell_response=REAL(side - 1, dp)*dcell, &
                                              gvecs_response=REAL(side - 1, dp)*dg, volume_response=REAL(side - 1, dp)*dvolume, &
                                              background_response=db, &
                                              poisson_weights_response=dkw, map=map, pair_geometry_response=pair_response)
            CALL check(ABS(cached_energy - exact), "Contracted residual-pair geometry preserves energy", 3.e-12_dp)
            CALL check(ABS(cached_response - trace), "Contracted residual-pair geometry response", 3.e-12_dp)
            DO a = 1, SIZE(centers)
               CALL check(MAXVAL(ABS(cached_potential(a)%values - potential(a)%values)), &
                          "Cached moving-center Coulomb adjoint", 3.e-12_dp)
            END DO
         END DO
         trace = REAL(SUM(CONJG(db)*adjoint), dp)
         DO a = 1, 2
            trace = trace + SUM(SPREAD(centers(a)%weights, 2, 1)*derivative(a)%density*potential(a)%values)
         END DO
         DO side = 1, 2
            shift = REAL(2*side - 3, dp)*step
            changed = centers
            DO a = 1, 2
               changed(a)%density(:, :) = centers(a)%density + shift*derivative(a)%density
            END DO
            CALL upf_inverse_coulomb_periodic(changed, cell, g, volume, background + shift*db, kw, &
                                              samples(side), potential, adjoint, periodicity=periodicity)
            CALL upf_inverse_coulomb_periodic(changed, cell, g, volume, background + shift*db, kw, &
                                              cached_energy, cached_potential, cached_adjoint, map=map)
            CALL check(ABS(cached_energy - samples(side)), "Cached periodic Coulomb density update", 3.e-12_dp)
         END DO
         CALL check(ABS((samples(2) - samples(1))/(2.0_dp*step) - trace), "Periodic Coulomb density variation", 3.e-10_dp)
         DO side = 1, 2
            shift = REAL(2*side - 3, dp)*step
            changed = centers
            DO a = 1, 2
               changed(a)%position = centers(a)%position + shift*derivative(a)%position
               changed(a)%radii(:) = centers(a)%radii + shift*derivative(a)%radii
               changed(a)%weights(:) = centers(a)%weights + shift*derivative(a)%weights
               changed(a)%density(:, :) = centers(a)%density + shift*derivative(a)%density
               changed(a)%shapes(:, :) = centers(a)%shapes + shift*derivative(a)%shapes
            END DO
            CALL upf_inverse_coulomb_periodic(changed, cell + shift*dcell, g + shift*dg, volume + shift*dvolume, &
                                              background + shift*db, kw + shift*dkw, samples(side), potential, adjoint, &
                                              periodicity=periodicity)
            CALL upf_inverse_coulomb_prepare(changed, cell + shift*dcell, g + shift*dg, volume + shift*dvolume, &
                                             map, periodicity)
            CALL upf_inverse_coulomb_density(changed, cell + shift*dcell, g + shift*dg, volume + shift*dvolume, &
                                             density_samples(:, side), map)
         END DO
         CALL check(ABS((samples(2) - samples(1))/(2.0_dp*step) - response), "Complete periodic Coulomb joint response", 3.e-9_dp)
         CALL check(MAXVAL(ABS((density_samples(:, 2) - density_samples(:, 1))/(2.0_dp*step) - density_response)), &
                    "Complete signed density joint geometry response", 3.e-10_dp)
      END DO
      ! Isolate two nonintersecting residuals. The cached map omits their cross blocks.
      changed = centers
      changed(2)%position(1) = 3.0_dp
      periodicity = 0
      CALL upf_inverse_coulomb_prepare(changed, cell, g, volume, map, periodicity, comm=comm)
      CALL upf_inverse_coulomb_periodic(changed, cell, g, volume, background, kw, energy, potential, adjoint, &
                                        response=response, center_response=derivative, cell_response=dcell, &
                                        gvecs_response=dg, volume_response=dvolume, background_response=db, &
                                        poisson_weights_response=dkw, periodicity=periodicity)
      CALL upf_inverse_coulomb_periodic(changed, cell, g, volume, background, kw, cached_energy, &
                                        cached_potential, cached_adjoint, response=cached_response, &
                                        center_response=derivative, cell_response=dcell, gvecs_response=dg, &
                                        volume_response=dvolume, background_response=db, &
                                        poisson_weights_response=dkw, map=map)
      CALL check(ABS(cached_energy - energy), "Coulomb energy with disjoint residuals", 3.e-12_dp)
      CALL check(ABS(cached_response - response), "Coulomb response with disjoint residuals", 3.e-12_dp)
      DO a = 1, SIZE(changed)
         CALL check(MAXVAL(ABS(cached_potential(a)%values - potential(a)%values)), &
                    "Coulomb adjoint with disjoint residuals", 3.e-12_dp)
      END DO
      ! The nonzero Fourier rows are the two Nyquist representatives along the first axis.
      changed = centers
      DO a = 1, SIZE(centers)
         changed(a)%position = derivative(a)%position
         changed(a)%radii = 0.0_dp
         changed(a)%weights = 0.0_dp
         changed(a)%density = 0.0_dp
         changed(a)%shapes = 0.0_dp
      END DO
      CALL upf_inverse_coulomb_prepare(centers, cell, g, volume, map, grid_shape=[2, 3, 3])
      CALL upf_inverse_coulomb_periodic(centers, cell, g, volume, background, kw, cached_energy, &
                                        cached_potential, cached_adjoint, response=cached_response, center_response=changed, &
                                        cell_response=0.0_dp*dcell, gvecs_response=0.0_dp*dg, volume_response=0.0_dp, &
                                        background_response=0.0_dp*db, poisson_weights_response=0.0_dp*dkw, map=map)
      CALL upf_inverse_coulomb_density(centers, cell, g, volume, density_g, map, density_response, &
                                       changed, 0.0_dp*dg, 0.0_dp, cell_response=0.0_dp*dcell)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         changed = centers
         DO a = 1, SIZE(centers)
            changed(a)%position = centers(a)%position + shift*derivative(a)%position
         END DO
         CALL upf_inverse_coulomb_prepare(changed, cell, g, volume, map, grid_shape=[2, 3, 3])
         CALL upf_inverse_coulomb_periodic(changed, cell, g, volume, background, kw, samples(side), &
                                           potential, adjoint, map=map)
         CALL upf_inverse_coulomb_density(changed, cell, g, volume, density_samples(:, side), map)
      END DO
      CALL check(ABS((samples(2) - samples(1))/(2.0_dp*step) - cached_response), &
                 "Atomic translation on aliased Fourier rows", 3.e-10_dp)
      CALL check(MAXVAL(ABS((density_samples(:, 2) - density_samples(:, 1))/(2.0_dp*step) - density_response)), &
                 "Complete signed density translation on aliased Fourier rows", 3.e-10_dp)
   END SUBROUTINE check_periodic_coulomb

! **************************************************************************************************
!> \brief Check the image reflections for mixed parity shells and an off-diagonal cell variation.
! **************************************************************************************************
   SUBROUTINE check_cartesian_self_images()
      COMPLEX(dp), PARAMETER                             :: background(1) = 0.0_dp
      INTEGER, PARAMETER                                 :: periodicity(3) = [1, 1, 0]
      REAL(dp), PARAMETER                                :: g(3, 1) = 0.0_dp, kw(1) = 0.0_dp

      COMPLEX(dp)                                        :: adjoint(1)
      INTEGER                                            :: i
      REAL(dp)                                           :: cached_energy, cell(3, 3), &
                                                            cell_gradient(3, 3), &
                                                            center_gradient(3, 1), dcell(3, 3), &
                                                            energy, response, volume
      TYPE(upf_inverse_coulomb_center_type)              :: center(1), direction(1)
      TYPE(upf_inverse_coulomb_map_type)                 :: map
      TYPE(upf_inverse_coulomb_potential_type), &
         ALLOCATABLE                                     :: cached_potential(:), potential(:)

      cell = 0.0_dp
      cell(1, 1) = 1.5_dp
      cell(2, 2) = 1.6_dp
      cell(3, 3) = 2.3_dp
      volume = 1.5_dp*1.6_dp*2.3_dp
      dcell = 0.0_dp
      dcell(1, 2) = 1.0_dp
      ALLOCATE (center(1)%radii, SOURCE=[0.45_dp, 1.2_dp])
      ALLOCATE (center(1)%weights, SOURCE=[0.2_dp, 0.4_dp])
      ALLOCATE (center(1)%l, SOURCE=[0, 1, 1, 1])
      ALLOCATE (center(1)%indices, SOURCE=[1, 2, 3, 4])
      ALLOCATE (center(1)%density(2, 4), center(1)%shapes(2, 4))
      DO i = 1, 4
         center(1)%density(:, i) = SIN(0.7_dp*i*center(1)%radii)/(1.0_dp + i)
         center(1)%shapes(:, i) = center(1)%radii**center(1)%l(i)*EXP(-0.9_dp*center(1)%radii**2)
      END DO
      direction = center
      direction(1)%radii = 0.0_dp
      direction(1)%weights = 0.0_dp
      direction(1)%density = 0.0_dp
      direction(1)%shapes = 0.0_dp
      CALL upf_inverse_coulomb_periodic(center, cell, g, volume, background, kw, energy, potential, adjoint, &
                                        response=response, center_response=direction, cell_response=dcell, &
                                        gvecs_response=g, volume_response=0.0_dp, background_response=background, &
                                        poisson_weights_response=kw, periodicity=periodicity)
      CPASSERT(ABS(response) > 1.0e-7_dp)
      CALL upf_inverse_coulomb_prepare(center, cell, g, volume, map, periodicity, comm=comm)
      CALL upf_inverse_coulomb_periodic(center, cell, g, volume, background, kw, cached_energy, cached_potential, &
                                        adjoint, map=map)
      CALL upf_inverse_coulomb_pair_geometry(center, map, center_gradient, cell_gradient, comm)
      CALL check(ABS(cached_energy - energy), "Reflected self-image energy", 3.e-13_dp)
      CALL check(MAXVAL(ABS(cached_potential(1)%values - potential(1)%values)), "Reflected self-image potential", 3.e-13_dp)
      CALL check(ABS(cell_gradient(1, 2) - response), "Reflected self-image shear response", 3.e-12_dp)
      CALL upf_inverse_coulomb_pair_geometry(center, map, center_gradient, cell_gradient, comm, cell_derivative=.FALSE.)
      CALL check(MAXVAL(ABS(center_gradient)), "Self-image position covector without stress", TINY(1.0_dp))
      CALL check(MAXVAL(ABS(cell_gradient)), "Omitted self-image shear response", TINY(1.0_dp))
   END SUBROUTINE check_cartesian_self_images
! **************************************************************************************************
!> \brief Translated shell theorem, overlap, reciprocity and joint geometry response.
! **************************************************************************************************
   SUBROUTINE check_pair_coulomb()
      INTEGER, PARAMETER                                 :: indices(4) = [1, 2, 3, 4], &
                                                            ls(4) = [0, 1, 1, 1]

      INTEGER                                            :: i, j, side
      REAL(dp) :: a(2), b(2), d(3), da(2), db(2), dd(3), distance, exact, kernel(2, 4, 2, 4), &
         response(2, 4, 2, 4), reverse(2, 4, 2, 4), samples(2, 4, 2, 4, 2), shift, &
         zonal(2, 1, 2, 1), zonal_response(2, 1, 2, 1)

      a = [0.7_dp, 1.3_dp]
      b = [0.5_dp, 1.1_dp]
      da = [0.013_dp, -0.007_dp]
      db = [-0.011_dp, 0.017_dp]
      dd = [0.019_dp, -0.023_dp, 0.009_dp]
      DO j = 1, 3
         d = REAL(j, dp)*[0.6_dp, -0.4_dp, 0.3_dp]
         distance = SQRT(SUM(d**2))
         CALL upf_inverse_coulomb_pair_kernel(a, ls, indices, b, ls, indices, d, &
                                              kernel, response, da, db, dd)
         CALL upf_inverse_coulomb_pair_kernel(b, ls, indices, a, ls, indices, -d, reverse)
         DO i = 1, 2
            DO side = 1, 2
               IF (distance >= a(i) + b(side)) THEN
                  exact = 4.0_dp*pi/distance
               ELSE IF (distance <= ABS(a(i) - b(side))) THEN
                  exact = 4.0_dp*pi/MAX(a(i), b(side))
               ELSE
                  exact = pi/(distance*a(i)*b(side))* &
                          (2.0_dp*distance*(a(i) + b(side)) - distance**2 - (a(i) - b(side))**2)
               END IF
               CALL check(ABS(kernel(i, 1, side, 1) - exact), "Translated monopole shells", 3.e-12_dp)
               CALL check(MAXVAL(ABS(kernel(i, :, side, :) - TRANSPOSE(reverse(side, :, i, :)))), &
                          "Translated Coulomb reciprocity", 1.e-12_dp)
            END DO
         END DO
         DO side = 1, 2
            shift = REAL(2*side - 3, dp)*step
            CALL upf_inverse_coulomb_pair_kernel(a + shift*da, ls, indices, b + shift*db, ls, indices, &
                                                 d + shift*dd, samples(:, :, :, :, side))
         END DO
         CALL check(MAXVAL(ABS((samples(:, :, :, :, 2) - samples(:, :, :, :, 1))/(2.0_dp*step) - response)), &
                    "Translated Coulomb joint response", 3.e-9_dp)
      END DO
      ! Different source radii share the contained-shell map, including their distinct radial motion.
      b = [1.6_dp, 2.1_dp]
      d = [0.06_dp, -0.04_dp, 0.03_dp]
      CALL upf_inverse_coulomb_pair_kernel(a, ls, indices, b, ls, indices, d, &
                                           kernel, response, da, db, dd)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_inverse_coulomb_pair_kernel(a + shift*da, ls, indices, b + shift*db, ls, indices, &
                                              d + shift*dd, samples(:, :, :, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, :, 2) - samples(:, :, :, :, 1))/(2.0_dp*step) - response)), &
                 "Contained shell radial response", 3.e-9_dp)
      b = [0.5_dp, 1.1_dp]
      ! A source sphere passing through a target angular node is integrated in separate polar caps.
      d = [0.7_dp, 0.0_dp, 0.0_dp]
      CALL upf_inverse_coulomb_pair_kernel(a, ls, indices, b, ls, indices, d, &
                                           kernel, response, da, db, dd)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_inverse_coulomb_pair_kernel(a + shift*da, ls, indices, b + shift*db, ls, indices, &
                                              d + shift*dd, samples(:, :, :, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, :, 2) - samples(:, :, :, :, 1))/(2.0_dp*step) - response)), &
                 "Translated shell crossing response", 3.e-9_dp)
      d = [0.0_dp, 0.0_dp, a(2) + b(2)]
      CALL upf_inverse_coulomb_pair_kernel(a, ls, indices, b, ls, indices, d, &
                                           kernel, response, da, db, dd)
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_inverse_coulomb_pair_kernel(a + shift*da, ls, indices, b + shift*db, ls, indices, &
                                              d + shift*dd, samples(:, :, :, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, :, 2) - samples(:, :, :, :, 1))/(2.0_dp*step) - response)), &
                 "Translated tangent shell response", 3.e-9_dp)
      d = 0.0_dp
      CALL upf_inverse_coulomb_pair_kernel(a, ls, indices, b, ls, indices, d, kernel)
      CALL check(ABS(kernel(1, 2, 1, 2) - 4.0_dp*pi/3.0_dp*b(1)/a(1)**2), "Concentric dipole shells")
      CALL check(ABS(kernel(1, 2, 1, 3)), "Concentric harmonic orthogonality")
      ! The collinear l=6, m=0 pair has the binomial factor 12 choose 6.
      d = [0.0_dp, 0.0_dp, 3.0_dp]
      CALL upf_inverse_coulomb_pair_kernel(a, [6], [43], b, [6], [43], d, zonal, zonal_response, &
                                           0.0_dp*a, 0.0_dp*b, [0.0_dp, 0.0_dp, 1.0_dp])
      exact = 4.0_dp*pi*924.0_dp/13.0_dp*(a(2)*b(2))**6/d(3)**13
      CALL check(ABS(zonal(2, 1, 2, 1) - exact), "Separated l=6 zonal shells")
      CALL check(ABS(zonal_response(2, 1, 2, 1) + 13.0_dp*exact/d(3)), "Separated l=6 zonal shell response")
   END SUBROUTINE check_pair_coulomb
! **************************************************************************************************
!> \brief Original core normalization, finite endpoint and joint phase/lattice/volume derivative.
! **************************************************************************************************
   SUBROUTINE check_core_fourier()
      COMPLEX(dp)                                        :: dg(3, 3), dr(3, 3), &
                                                            radial_gradient(3, 1, 3), &
                                                            radial_values(3, 1), response(3), &
                                                            rho(3), samples(3, 2)
      INTEGER                                            :: side
      REAL(dp)                                           :: delta_g(3, 3), delta_r(3), g(3, 3), &
                                                            lattice(3, 3), points(3, 3), &
                                                            position(3), shift
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(upf_radial_fields_type)                       :: field

      pot%pseudo_type = "NC"
      IF (upf_uses_model_core_tau(pot)) ERROR STOP "NC without a core tau table selected a model"
      pot%is_ultrasoft = .TRUE.
      IF (.NOT. upf_uses_model_core_tau(pot)) ERROR STOP "USPP must validate its model-core data"
      pot%is_ultrasoft = .FALSE.
      ALLOCATE (pot%r(5), pot%rab(5), pot%rho_nlcc(5), pot%tau_nlcc(5))
      IF (.NOT. upf_uses_model_core_tau(pot)) ERROR STOP "Explicit NC core tau was ignored"
      pot%is_paw = .TRUE.
      IF (upf_uses_model_core_tau(pot)) ERROR STOP "PAW must use its core reconstruction"
      pot%is_paw = .FALSE.
      pot%r(:) = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp]
      pot%rab = 0.5_dp
      pot%rho_nlcc(:) = [1.0_dp, 0.8_dp, 0.5_dp, 0.2_dp, 0.1_dp]
      pot%core_correction = .TRUE.
      pot%tau_nlcc(:) = [0.2_dp, 0.5_dp, 0.8_dp, 0.3_dp, 0.05_dp]
      pot%tau_nlcc_convention = 'HARTREE_PER_VOLUME'
      g(:, 1) = 0.0_dp
      g(:, 2) = [0.3_dp, -0.2_dp, 0.4_dp]
      g(:, 3) = -g(:, 2)
      position = [0.2_dp, -0.3_dp, 0.1_dp]
      delta_r = [0.02_dp, 0.01_dp, -0.03_dp]
      delta_g = 0.02_dp*g
      CALL upf_core_fourier(pot, g, position, 3.0_dp, rho, dr, dg)
      CALL check(ABS(3.0_dp*rho(1) - 4.0_dp*pi/6.0_dp* &
                     SUM([1.0_dp, 4.0_dp, 2.0_dp, 4.0_dp, 1.0_dp]*pot%r**2*pot%rho_nlcc)), "Original core zero mode", 1.e-12_dp)
      CALL check(ABS(rho(3) - CONJG(rho(2))), "Original core Fourier reality", 1.e-12_dp)
      response = SUM(dr*SPREAD(delta_r, 2, 3), DIM=1) + SUM(dg*delta_g, DIM=1) - 0.01_dp*rho
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_core_fourier(pot, g + shift*delta_g, position + shift*delta_r, &
                               3.0_dp*(1.0_dp + 0.01_dp*shift), samples(:, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, 2) - samples(:, 1))/(2.0_dp*step) - response)), "Original core joint response", 2.e-9_dp)
      CALL upf_core_kinetic_fourier(pot, g, position, 3.0_dp, rho, dr, dg)
      CALL check(ABS(3.0_dp*rho(1) - 4.0_dp*pi/6.0_dp* &
                     SUM([1.0_dp, 4.0_dp, 2.0_dp, 4.0_dp, 1.0_dp]*pot%r**2*pot%tau_nlcc)), "Core tau zero mode", 1.e-12_dp)
      response = SUM(dr*SPREAD(delta_r, 2, 3), DIM=1) + SUM(dg*delta_g, DIM=1) - 0.01_dp*rho
      DO side = 1, 2
         shift = REAL(2*side - 3, dp)*step
         CALL upf_core_kinetic_fourier(pot, g + shift*delta_g, position + shift*delta_r, &
                                       3.0_dp*(1.0_dp + 0.01_dp*shift), samples(:, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, 2) - samples(:, 1))/(2.0_dp*step) - response)), "Core tau joint response", 2.e-9_dp)
      ! A supplied nonzero endpoint is part of the original finite radial domain.
      CALL upf_core_radial_init(pot%r, pot%rho_nlcc, field)
      points = 0.0_dp
      points(3, :) = [1.5_dp, 2.0_dp, 2.5_dp]
      CALL upf_radial_fields_periodic(field, points, [0.0_dp, 0.0_dp, 0.0_dp], g, &
                                      RESHAPE([0, 0, 0], [3, 1]), [0.0_dp, 0.0_dp, 0.0_dp], &
                                      radial_values, radial_gradient)
      CALL check(MAXVAL(ABS(radial_values(:, 1) - [0.2_dp, 0.1_dp, 0.0_dp])), &
                 "Original finite spherical core samples", 1.e-13_dp)
      CALL check(MAXVAL(ABS(radial_gradient(3, 1, :))), "Exterior finite core gradient", 0.0_dp)
      ! The first translated image touches the evaluation box at its finite endpoint.
      lattice = 0.0_dp
      lattice(3, 3) = 4.5_dp
      CALL upf_radial_fields_periodic(field, points, [0.0_dp, 0.0_dp, 0.0_dp], lattice, &
                                      RESHAPE([0, 0, 0, 0, 0, 1, 0, 0, 2], [3, 3]), [0.0_dp, 0.0_dp, 0.5_dp], &
                                      radial_values)
      CALL check(MAXVAL(ABS(radial_values(:, 1) - [0.2_dp, 0.1_dp, -0.1_dp])), &
                 "Periodic finite core endpoint on the evaluation box", 1.e-13_dp)

      pot%core_correction = .FALSE.
      CALL upf_core_fourier(pot, g, position, 3.0_dp, rho, dr, dg)
      CALL check(MAXVAL(ABS(rho)) + MAXVAL(ABS(dr)) + MAXVAL(ABS(dg)), "Absent partial core", 0.0_dp)
   END SUBROUTINE check_core_fourier

! **************************************************************************************************
!> \brief Signed shell/PW coupling, reciprocal zero limit and joint geometry response.
! **************************************************************************************************
   SUBROUTINE check_fourier_coulomb()
      INTEGER, PARAMETER                                 :: ng = 4, nh = 3, nr = 2

      COMPLEX(dp)                                        :: derivative(ng, nr, nh), &
                                                            kernel(ng, nr, nh), other(ng, nr, nh), &
                                                            samples(ng, nr, nh, 2)
      INTEGER                                            :: axis, info, l(nh), lm(nh), &
                                                            miller(3, ng), side
      REAL(dp) :: cell(3, 3), changed_cell(3, 3), dcell(3, 3), deformation(3, 3), dg(3, ng), &
         dp_center(3), dr(nr), dvolume, g(3, ng), inverse_cell(3, 3), position(3), radii(nr), &
         shift, volume

      radii = [0.3_dp, 1.2_dp]
      l = [0, 1, 2]
      lm = [1, 3, 7]
      g(:, 1) = 0.0_dp
      g(:, 2) = [0.7_dp, 0.0_dp, 0.0_dp]
      g(:, 3) = [0.3_dp, -0.2_dp, 0.4_dp]
      g(:, 4) = -g(:, 3)
      position = [0.2_dp, -0.7_dp, 0.4_dp]
      volume = 7.0_dp
      dr = [0.07_dp, -0.03_dp]
      dg = 0.13_dp - 0.1_dp*g
      dp_center = [-0.04_dp, 0.08_dp, 0.02_dp]
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, derivative, &
                                              dr, dg, dp_center, 0.3_dp)
      CALL check(MAXVAL(ABS(kernel(1, :, 1) - SQRT(4*pi)/volume)), 'shell monopole Fourier normalization')
      CALL check(MAXVAL(ABS(kernel(1, :, 2:))), 'zero higher shell multipoles at G=0', 0.0_dp)
      CALL check(MAXVAL(ABS(kernel(2, :, 1) - SQRT(4*pi)/volume* &
                            EXP(CMPLX(0.0_dp, -DOT_PRODUCT(g(:, 2), position), dp))* &
                            SIN(0.7_dp*radii)/(0.7_dp*radii))), 'analytic spherical shell form factor')
      CALL check(MAXVAL(ABS(kernel(3, :, :) - CONJG(kernel(4, :, :)))), 'real density reciprocal conjugacy')
      CALL check(MAXVAL(ABS(derivative(1, :, 2) - CMPLX(0.0_dp, &
                                               -SQRT(12*pi)/volume*radii*dg(3, 1)/3.0_dp, dp))), 'dipole Fourier derivative at G=0')
      DO side = 1, 2
         shift = step*(2*side - 3)
         CALL upf_inverse_coulomb_fourier_kernel(radii + shift*dr, l, lm, g + shift*dg, &
                                                 position + shift*dp_center, volume + shift*0.3_dp, samples(:, :, :, side))
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, 2) - samples(:, :, :, 1))/(2*step) - derivative)), &
                 'shell Fourier radius center reciprocal volume response', 2.e-9_dp)
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, other)
      CALL check(MAXVAL(ABS(kernel - other)), 'optional Fourier response preserves forward map', 0.0_dp)

      ! A real grid needs independent boundary signs, beyond reciprocal conjugacy.
      cell = 0.0_dp
      DO axis = 1, 3
         cell(axis, axis) = REAL(8 - axis, dp)
      END DO
      miller(:, 1) = 0
      miller(:, 2) = [-3, 0, 0]
      miller(:, 3) = [-3, -3, 1]
      miller(:, 4) = [-3, -3, -3]
      lm(3) = 5
      position = 0.0_dp
      inverse_cell = cell
      CALL invmat(inverse_cell, info)
      IF (info /= 0) ERROR STOP 'Singular Fourier boundary cell'
      g = 2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp))
      volume = det_3x3(cell)
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, &
                                              cell=cell, grid_shape=[6, 6, 6])
      CALL check(MAXVAL(ABS(kernel(3:, :, 3))), 'independent atomic quadrupole boundary signs', 2.e-15_dp)
      cell(1, 2) = 0.3_dp
      cell(2, 3) = 0.2_dp
      inverse_cell = cell
      CALL invmat(inverse_cell, info)
      IF (info /= 0) ERROR STOP 'Singular sheared Fourier boundary cell'
      g = 2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp))
      position = [0.2_dp, -0.7_dp, 0.4_dp]
      dcell = RESHAPE([0.03_dp, -0.01_dp, 0.02_dp, 0.01_dp, -0.02_dp, 0.01_dp, -0.02_dp, 0.03_dp, 0.01_dp], [3, 3])
      deformation = MATMUL(dcell, inverse_cell)
      dg = -MATMUL(TRANSPOSE(deformation), g)
      dvolume = volume*(deformation(1, 1) + deformation(2, 2) + deformation(3, 3))
      CALL upf_inverse_coulomb_fourier_kernel(radii, l, lm, g, position, volume, kernel, derivative, &
                                              dr, dg, dp_center, dvolume, cell, [6, 6, 6], dcell)
      DO side = 1, 2
         shift = step*(2*side - 3)
         changed_cell = cell + shift*dcell
         inverse_cell = changed_cell
         CALL invmat(inverse_cell, info)
         IF (info /= 0) ERROR STOP 'Singular displaced Fourier boundary cell'
         CALL upf_inverse_coulomb_fourier_kernel(radii + shift*dr, l, lm, &
                                               2*pi*MATMUL(TRANSPOSE(inverse_cell), REAL(miller, dp)), position + shift*dp_center, &
                                             det_3x3(changed_cell), samples(:, :, :, side), cell=changed_cell, grid_shape=[6, 6, 6])
      END DO
      CALL check(MAXVAL(ABS((samples(:, :, :, 2) - samples(:, :, :, 1))/(2*step) - derivative)), &
                 'real boundary shell center and general cell response', 2.e-9_dp)
   END SUBROUTINE check_fourier_coulomb

! **************************************************************************************************
!> \brief Signed Coulomb reciprocity, shell self term, moment compensation and energy adjoints.
! **************************************************************************************************
   SUBROUTINE check_radial_coulomb()
      INTEGER, PARAMETER                                 :: nh = 3, nr = 3

      INTEGER                                            :: channel, l(nh), side
      REAL(dp) :: adjoint(nr, nh), compensation(nr, nh), density(nr, nh), dr(nr), dw(nr), energy, &
         energy_other, moments(nh), one_density(1, 1), one_potential(1, 1), other(nr, nh), &
         potential(nr, nh), radii(nr), residual(nr, nh), response, samples(2), shapes(nr, nh), &
         shift, vp(nr, nh), weights(nr)

      ! An orthonormal monopole on one radial shell has E=2*pi*(w*rho)**2/r.
      one_density = 0.7_dp
      CALL upf_inverse_coulomb_radial([0.8_dp], [0.3_dp], [0], one_density, one_potential, energy)
      CALL check(ABS(energy - 2*pi*(0.3_dp*0.7_dp)**2/0.8_dp), 'Coulomb shell self energy')
      CALL upf_inverse_coulomb_radial([0.8_dp], [0.3_dp], [2], one_density, one_potential, energy)
      CALL check(ABS(energy - 2*pi*(0.3_dp*0.7_dp)**2/(5*0.8_dp)), 'Coulomb higher multipole shell')
      ! Unordered radii and signed, repeated-l channels are intentional.
      radii = [1.7_dp, 0.3_dp, 0.8_dp]
      weights = [0.4_dp, 0.2_dp, 0.7_dp]
      l = [0, 2, 2]
      density = RESHAPE([0.1_dp, -0.3_dp, 0.2_dp, -0.2_dp, 0.7_dp, -0.1_dp, &
                         0.3_dp, -0.2_dp, 0.4_dp], [nr, nh])
      other = 0.13_dp + 0.2_dp*density
      dr = [0.02_dp, -0.01_dp, 0.03_dp]
      dw = 0.03_dp*weights
      CALL upf_inverse_coulomb_radial(radii, weights, l, density, potential, energy)
      CALL upf_inverse_coulomb_radial(radii, weights, l, other, vp, energy_other)
      CALL check(ABS(SUM(SPREAD(weights, 2, nh)*(density*vp - other*potential))), 'signed Coulomb reciprocity')
      CALL check(MAX(0.0_dp, -energy), 'signed Coulomb nonnegative self energy', 0.0_dp)
      CALL upf_inverse_coulomb_radial_response(radii, weights, l, density, dr, dw, other, response)
      DO side = 1, 2
         shift = step*(2*side - 3)
         CALL upf_inverse_coulomb_radial(radii + shift*dr, weights + shift*dw, l, &
                                         density + shift*other, vp, samples(side))
      END DO
      CALL check(ABS((samples(2) - samples(1))/(2*step) - response), 'Coulomb density measure kernel response', 2.e-9_dp)
      DO channel = 1, nh
         shapes(:, channel) = radii**l(channel)*EXP(-0.6_dp*radii**2)
      END DO
      CALL upf_inverse_coulomb_compensate(radii, weights, l, density, shapes, compensation, residual, moments)
      CALL check(MAXVAL(ABS(density - compensation - residual)), 'Coulomb compensation density closure')
      DO channel = 1, nh
         CALL check(ABS(SUM(weights*radii**l(channel)*residual(:, channel))), 'zero compensated exterior moment')
         CALL check(ABS(moments(channel) - SUM(weights*radii**l(channel)*compensation(:, channel))), &
                    'original signed exterior moment retained')
      END DO
      CALL upf_inverse_coulomb_radial(radii, weights, l, residual, potential, energy)
      CALL upf_inverse_coulomb_compensation_adjoint(radii, weights, l, shapes, potential, adjoint)
      response = SUM(SPREAD(weights, 2, nh)*other*adjoint)
      DO side = 1, 2
         shift = step*(2*side - 3)
         CALL upf_inverse_coulomb_compensate(radii, weights, l, density + shift*other, shapes, &
                                             compensation, residual, moments)
         CALL upf_inverse_coulomb_radial(radii, weights, l, residual, vp, samples(side))
      END DO
      CALL check(ABS((samples(2) - samples(1))/(2*step) - response), 'occupation-dependent compensation adjoint', 2.e-9_dp)
      density = 0.0_dp
      CALL upf_inverse_coulomb_radial(radii, weights, l, density, potential, energy)
      CALL check(MAXVAL(ABS(potential)) + ABS(energy), 'exact zero NC Coulomb residual', 0.0_dp)
   END SUBROUTINE check_radial_coulomb

! **************************************************************************************************
!> \brief Gaussian/residual closure, adjoint and joint field/measure response on complex rows.
! **************************************************************************************************
   SUBROUTINE check_density_residual()
      INTEGER, PARAMETER                                 :: nb = 2, np = 3

      COMPLEX(dp) :: c(nb, nb), center_difference(np, nb), center_gradient(np, nb, 3), dc(nb, nb), &
         dgr(np, nb, 3), dgs(np, nb, 3), dr(np, nb), ds(np, nb), gr(np, nb, 3), gs(np, nb, 3), &
         h(nb, nb), hr(nb, nb), hs(nb, nb), p(nb, nb), reference(np, nb), response(nb, nb), &
         soft(np, nb)
      INTEGER                                            :: axis, center, i, j, side
      REAL(dp) :: dw(np), gradient(np, 3), gradient_r(np, 3), gradient_s(np, 3), rho(np), &
         rho_r(np), rho_s(np), samples(2), shift, tau(np), tau_r(np), tau_s(np), value, vg(np, 3), &
         vn(np), vt(np), weights(np)

      c(:, 1) = [CMPLX(1.0_dp, 0.2_dp, dp), CMPLX(0.1_dp, -0.3_dp, dp)]
      c(:, 2) = [CMPLX(-0.4_dp, 0.3_dp, dp), CMPLX(0.2_dp, 0.5_dp, dp)]
      p = MATMUL(c, CONJG(TRANSPOSE(c)))
      DO j = 1, nb
         DO i = 1, np
            reference(i, j) = CMPLX(SIN(REAL(i + j, dp)), COS(REAL(i*j, dp)), dp)
            soft(i, j) = reference(i, j) + 0.1_dp*CONJG(reference(i, j))
            dr(i, j) = 0.07_dp*reference(i, j)
            ds(i, j) = 0.05_dp*soft(i, j)
            DO axis = 1, 3
               gr(i, j, axis) = CMPLX(COS(REAL(i + j + axis, dp)), SIN(REAL(i*j + axis, dp)), dp)
               gs(i, j, axis) = gr(i, j, axis) + 0.13_dp*CONJG(gr(i, j, axis))
               dgr(i, j, axis) = 0.03_dp*gr(i, j, axis)
               dgs(i, j, axis) = 0.09_dp*gs(i, j, axis)
            END DO
         END DO
      END DO
      weights = [0.3_dp, 0.5_dp, 0.7_dp]
      dw = 0.04_dp*weights
      vn = [0.2_dp, 0.7_dp, -0.3_dp]
      vt = [0.3_dp, 0.1_dp, 0.2_dp]
      vg = RESHAPE([0.1_dp, -0.2_dp, 0.3_dp, 0.4_dp, 0.5_dp, -0.6_dp, 0.7_dp, -0.8_dp, 0.9_dp], [np, 3])
      CALL upf_inverse_smooth_density(reference, gr, p, rho_r, gradient_r, tau_r)
      CALL upf_inverse_smooth_density(soft, gs, p, rho_s, gradient_s, tau_s)
      CALL upf_inverse_smooth_density(soft, gs, p, rho, tau=tau)
      CALL check(MAXVAL(ABS(rho - rho_s)), 'density without density gradient')
      CALL check(MAXVAL(ABS(tau - tau_s)), 'kinetic density without density gradient')
      CALL upf_inverse_smooth_density(reference, gr, p, rho, gradient, tau, c, [1.0_dp, 1.0_dp])
      CALL check(MAXVAL(ABS(rho - rho_r)), 'orbital/matrix density agreement')
      CALL check(MAXVAL(ABS(gradient - gradient_r)), 'orbital/matrix gradient agreement')
      CALL check(MAXVAL(ABS(tau - tau_r)), 'orbital/matrix kinetic agreement')
      CALL upf_inverse_density_residual(reference, gr, soft, gs, p, rho, gradient, tau)
      CALL check(MAXVAL(ABS(rho_r + rho - rho_s)), 'Gaussian/residual density closure')
      CALL check(MAXVAL(ABS(gradient_r + gradient - gradient_s)), 'Gaussian/residual gradient closure')
      CALL check(MAXVAL(ABS(tau_r + tau - tau_s)), 'Gaussian/residual kinetic closure')
      CALL upf_inverse_semilocal_pair(reference, reference, gr, gr, weights, vn, vg, vt, hr)
      CALL upf_inverse_semilocal_pair(soft, soft, gs, gs, weights, vn, vg, vt, hs)
      CALL upf_inverse_semilocal_residual(reference, gr, soft, gs, weights, vn, vg, vt, h)
      CALL check(MAXVAL(ABS(hr + h - hs)), 'Gaussian/residual operator closure')
      value = SUM(weights*(vn*rho + SUM(vg*gradient, DIM=2) + vt*tau))
      CALL check(ABS(value - REAL(SUM(h*CONJG(p)), dp)), 'signed density operator adjoint')
      ! Overlapping center fields carry opposite off-diagonal terms that must not be discarded.
      rho_s = 0.0_dp
      gradient_s = 0.0_dp
      tau_s = 0.0_dp
      hs = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, 2
         center_difference = (soft - reference)/2 + (2*center - 3)*0.2_dp*CONJG(reference)
         center_gradient = (gs - gr)/2 + (2*center - 3)*0.2_dp*CONJG(gr)
         CALL upf_inverse_cross_density(center_difference, soft + reference, center_gradient, gs + gr, &
                                        p, rho_r, gradient_r, tau_r)
         CALL upf_inverse_semilocal_pair(center_difference, soft + reference, center_gradient, gs + gr, &
                                         weights, vn, vg, vt, hr)
         hr = 0.5_dp*(hr + CONJG(TRANSPOSE(hr)))
         value = SUM(weights*(vn*rho_r + SUM(vg*gradient_r, DIM=2) + vt*tau_r))
         CALL check(ABS(value - REAL(SUM(hr*CONJG(p)), dp)), 'center residual operator adjoint')
         rho_s = rho_s + rho_r
         gradient_s = gradient_s + gradient_r
         tau_s = tau_s + tau_r
         hs = hs + hr
      END DO
      CALL check(MAXVAL(ABS(rho_s - rho)), 'overlapping center charge closure')
      CALL check(MAXVAL(ABS(gradient_s - gradient)), 'overlapping center gradient closure')
      CALL check(MAXVAL(ABS(tau_s - tau)), 'overlapping center kinetic closure')
      CALL check(MAXVAL(ABS(hs - h)), 'overlapping center operator closure')
      CALL upf_inverse_semilocal_response(soft - reference, soft + reference, gs - gr, gs + gr, &
                                          weights, vn, vg, vt, ds - dr, ds + dr, dgs - dgr, dgs + dgr, &
                                          dw, 0.05_dp*vn, 0.07_dp*vg, 0.09_dp*vt, response)
      DO side = 1, 2
         shift = step*(2*side - 3)
         CALL upf_inverse_density_residual(reference + shift*dr, gr + shift*dgr, soft + shift*ds, gs + shift*dgs, &
                                           p, rho, gradient, tau)
         samples(side) = SUM((weights + shift*dw)*((1.0_dp + 0.05_dp*shift)*vn*rho + &
                                                   (1.0_dp + 0.07_dp*shift)*SUM(vg*gradient, DIM=2) + &
                                                   (1.0_dp + 0.09_dp*shift)*vt*tau))
      END DO
      CALL check(ABS((samples(2) - samples(1))/(2*step) - REAL(SUM(response*CONJG(p)), dp)), &
                 'signed density geometry adjoint', 2.e-9_dp)
      CALL upf_inverse_density_residual(reference, gr, reference, gr, p, rho, gradient, tau)
      CALL check(MAXVAL(ABS(rho)) + MAXVAL(ABS(gradient)) + MAXVAL(ABS(tau)), 'exact zero NC residual', 0.0_dp)
      CALL upf_inverse_semilocal_residual(reference(:0, :), gr(:0, :, :), soft(:0, :), gs(:0, :, :), &
                                          weights(:0), vn(:0), vg(:0, :), vt(:0), h)
      CALL check(MAXVAL(ABS(h)), 'empty-row residual adjoint', 0.0_dp)
      ! A real occupied orbital near a node retains tau = |grad rho|^2/(8 rho).
      c = CMPLX(0.0_dp, 0.0_dp, dp)
      c(:, 1) = [CMPLX(1.0_dp, 0.0_dp, dp), CMPLX(-0.3_dp, 0.0_dp, dp)]
      p = MATMUL(c, CONJG(TRANSPOSE(c)))
      reference(:, 1) = CMPLX([0.3_dp + 2.0_dp**(-24), 0.3_dp - 1.e-5_dp, 0.3_dp + 1.e-6_dp], 0.0_dp, dp)
      reference(:, 2) = CMPLX(1.0_dp, 0.0_dp, dp)
      gr = CMPLX(0.0_dp, 0.0_dp, dp)
      gr(:, 1, 1) = CMPLX(1.0_dp, 0.0_dp, dp)
      CALL upf_inverse_smooth_density(reference, gr, p, rho, gradient, tau, c, [1.0_dp, 0.0_dp])
      IF (ANY(rho <= 0.0_dp)) ERROR STOP 'Occupied orbital lost its positive node density'
      CALL check(MAXVAL(ABS(SUM(gradient**2, DIM=2)/(8.0_dp*rho) - tau)), 'near-node one-orbital identity', 1.e-14_dp)
      p = CMPLX(0.0_dp, 0.0_dp, dp)
      CALL upf_inverse_smooth_density(reference, gr, p, rho, gradient, tau, c, [0.0_dp, 0.0_dp])
      CALL check(MAXVAL(ABS(rho)) + MAXVAL(ABS(gradient)) + MAXVAL(ABS(tau)), 'empty orbital spin fields', 0.0_dp)
      c(:, 1) = [CMPLX(1.0_dp, 0.2_dp, dp), CMPLX(0.1_dp, -0.3_dp, dp)]
      c(:, 2) = [CMPLX(-0.4_dp, 0.3_dp, dp), CMPLX(0.2_dp, 0.5_dp, dp)]
      dc = 0.1_dp*CONJG(TRANSPOSE(c))
      p = MATMUL(dc*SPREAD([0.75_dp, 0.25_dp], 1, nb), CONJG(TRANSPOSE(c)))
      p = p + CONJG(TRANSPOSE(p)) + MATMUL(c*SPREAD([0.1_dp, -0.1_dp], 1, nb), CONJG(TRANSPOSE(c)))
      CALL upf_inverse_smooth_density(soft, gs, p, rho_r, gradient_r, tau_r)
      CALL upf_inverse_smooth_density(soft, gs, p, rho, gradient, tau, c, [0.75_dp, 0.25_dp], dc, [0.1_dp, -0.1_dp])
      CALL check(MAXVAL(ABS(rho - rho_r)), 'factor density response with occupation changes')
      CALL check(MAXVAL(ABS(gradient - gradient_r)), 'factor gradient response with occupation changes')
      CALL check(MAXVAL(ABS(tau - tau_r)), 'factor kinetic response with occupation changes')
   END SUBROUTINE check_density_residual

! **************************************************************************************************
!> \brief Compare density congruence to independently projected occupied orbitals.
! **************************************************************************************************
   SUBROUTINE check_projector_density()
      COMPLEX(dp) :: c(2, 2), complex_operator(2, 2), density(2, 2), expected_operator(2, 2), &
         fields(2, 2, 2), fields_direction(2, 2, 2), nonsymmetric(3, 3), &
         orbital_direction(2, 1, 2), orbitals(2, 1, 2), pair(2, 1), parallel_density(3, 3), &
         projected(3, 3), projector_rows(2, 1), q(3, 3), reference(3, 3), stable_operator(1, 1), &
         w(3, 2), wc(3, 2)
      INTEGER                                            :: i, j
      REAL(dp)                                           :: displacement(2), expected, kernel(2, 2), &
                                                            occupation_direction(1, 2), &
                                                            occupations(1, 2), value, weights(2)
      TYPE(twofold_real_type)                            :: complex_kernel(3, 3), &
                                                            operator_kernel(2, 2), retained(2, 2)

      DO j = 1, 2
         DO i = 1, 2
            c(i, j) = CMPLX(SIN(REAL(i + j, dp)), COS(REAL(i*j, dp)), dp)
         END DO
         DO i = 1, 3
            w(i, j) = 60.0_dp*CMPLX(COS(REAL(i + j, dp)), SIN(REAL(i*j, dp)), dp)
         END DO
      END DO
      density = MATMUL(c, CONJG(TRANSPOSE(c)))
      CALL upf_inverse_projector_density(w, density, projected)
      wc = MATMUL(w, c)
      reference = MATMUL(wc, CONJG(TRANSPOSE(wc)))
      CALL check(MAXVAL(ABS(projected - reference))/MAXVAL(ABS(reference)), 'projected occupied orbitals')
      CALL check(MAXVAL(ABS(projected - CONJG(TRANSPOSE(projected)))), 'Hermitian projector density', 0.0_dp)
      CALL upf_inverse_projector_density(w, density, parallel_density, comm)
      CALL check(MAXVAL(ABS(parallel_density - projected))/MAXVAL(ABS(reference)), &
                 'Distributed projector rows including empty ranks')
      q = reference/MAXVAL(ABS(reference))
      CALL check(ABS(SUM(projected*CONJG(q)) - &
                     SUM(density*CONJG(MATMUL(CONJG(TRANSPOSE(w)), MATMUL(q, w)))))/MAXVAL(ABS(reference)), &
                 'projector density operator adjoint')
      CALL upf_inverse_projector_pair(w, q, w, complex_operator, comm)
      expected_operator = MATMUL(CONJG(TRANSPOSE(w)), MATMUL(q, w))
      CALL check(MAXVAL(ABS(complex_operator - expected_operator))/MAXVAL(ABS(expected_operator)), &
                 'Distributed Gaussian columns retain the projector adjoint')
      nonsymmetric = q
      nonsymmetric(1, 2) = nonsymmetric(1, 2) + CMPLX(0.3_dp, -0.2_dp, dp)
      CALL upf_inverse_projector_pair(w, nonsymmetric, w(:, 1:1), pair, comm)
      CALL check(MAXVAL(ABS(pair - MATMUL(CONJG(TRANSPOSE(w)), MATMUL(nonsymmetric, w(:, 1:1)))))/ &
                 MAXVAL(ABS(expected_operator)), 'Rectangular nonsymmetric distributed projector pair')
      complex_kernel%hi = REAL(q, dp)
      complex_kernel%lo = 0.0_dp
      CALL upf_inverse_projector_operator(w, complex_kernel, complex_operator)
      expected_operator = MATMUL(CONJG(TRANSPOSE(w)), MATMUL(CMPLX(REAL(q, dp), KIND=dp), w))
      CALL check(MAXVAL(ABS(complex_operator - expected_operator))/MAXVAL(ABS(expected_operator)), &
                 'Complex projector-potential congruence')
      ! Forming the occupation matrix first loses this signed quadratic contribution.
      fields = CMPLX(0.0_dp, 0.0_dp, dp)
      fields(1, 1, :) = CMPLX(1.5_dp, 0.5_dp, dp)
      fields(2, 2, :) = CMPLX(1.5_dp, 0.5_dp, dp)
      kernel = 0.0_dp
      kernel(1, 1) = 1.0_dp
      kernel(2, 2) = -1.0_dp
      displacement = [2.0_dp**(-28), 2.0_dp**(-29)]
      weights = [0.37_dp, 0.63_dp]
      occupations = 1.0_dp
      DO i = 1, 2
         orbitals(1, 1, i) = CMPLX(1.0_dp, 1.0_dp, dp)
         orbitals(2, 1, i) = CMPLX(1.0_dp - displacement(i), 1.0_dp + displacement(i), dp)
      END DO
      expected = -5.0_dp*SUM(weights*displacement**2)
      value = upf_inverse_orbital_expectation(fields, kernel, orbitals, occupations, weights, 0.0_dp)
      CALL check(ABS(value - expected), 'Compensated signed orbital density with unequal k weights', 1.e-31_dp)
      CALL upf_inverse_orbital_projector_density(fields, orbitals, occupations, weights, retained)
      value = twofold_value(twofold_add(retained(1, 1), &
                                        twofold_real_type(-retained(2, 2)%hi, -retained(2, 2)%lo)))
      CALL check(ABS(value - expected), 'Retained signed projector occupation', 1.e-31_dp)
      orbital_direction = CMPLX(0.0_dp, 0.0_dp, dp)
      occupation_direction(1, :) = [0.1_dp, -0.2_dp]
      DO i = 1, 2
         orbital_direction(2, 1, i) = CMPLX(-displacement(i), displacement(i), dp)
      END DO
      CALL upf_inverse_orbital_projector_density(fields, orbitals, occupations, weights, retained, &
                                                 orbital_direction, occupation_direction)
      expected = -5.0_dp*SUM(weights*(2.0_dp + occupation_direction(1, :))*displacement**2)
      value = twofold_value(twofold_add(retained(1, 1), &
                                        twofold_real_type(-retained(2, 2)%hi, -retained(2, 2)%lo)))
      CALL check(ABS(value - expected), 'Retained coefficient and occupation response', 1.e-31_dp)
      fields_direction = 0.5_dp*fields
      CALL upf_inverse_orbital_projector_density(fields, orbitals, occupations, weights, retained, &
                                                 orbital_direction, occupation_direction, fields_direction)
      expected = -5.0_dp*SUM(weights*(3.0_dp + occupation_direction(1, :))*displacement**2)
      value = twofold_value(twofold_add(retained(1, 1), &
                                        twofold_real_type(-retained(2, 2)%hi, -retained(2, 2)%lo)))
      CALL check(ABS(value - expected), 'Joint moving-projector coefficient and occupation response', 1.e-31_dp)
      operator_kernel = twofold_real_type()
      operator_kernel(1, 1)%hi = 1.0_dp
      operator_kernel(2, 2)%hi = -1.0_dp
      operator_kernel(2, 2)%lo = 2.0_dp**(-80)
      projector_rows = CMPLX(1.5_dp, 0.5_dp, dp)
      CALL upf_inverse_projector_operator(projector_rows, operator_kernel, stable_operator)
      CALL check(ABS(stable_operator(1, 1) - 2.5_dp*2.0_dp**(-80)), &
                 'Retained signed projector-potential congruence', 1.e-40_dp)

   END SUBROUTINE check_projector_density

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_inverse()
      INTEGER, PARAMETER                                 :: nb = 2, nf = 5, np = 3

      COMPLEX(KIND=dp) :: actual(nb, nb), b(np, nb), bd(np, np), chi(nf, nb), db(np, nb), &
         dchi(nf, nb), dd(np, np), ddd(np, np), ddelta(nf, np), ddg(np, nb), delta(nf, np), &
         dg(np, nb), dgd(nb, np), dgg(nb, nb), dk(np, np), donsite(np, np), dop(nf, nf), &
         dprojector(np, nf), ds(nf, nb), dw(np, nb), empty_b(0, nb), empty_delta(nf, 0), &
         empty_q(0, 0), empty_w(0, nb), gb(np, nb), gd(nb, np), gg(nb, nb), gk(np, np), &
         gw(np, nb), images(nf, nb, 2), onsite(np, np), op(nf, nf), projected(np, nb), &
         projector(np, nf), reference(nb, nb), response(nb, nb), sampled(nb, nb, 2), &
         shifted_chi(nf, nb)
      COMPLEX(KIND=dp) :: shifted_delta(nf, np), shifted_op(nf, nf), shifted_p(np, nf), &
         shifted_q(np, np), soft(nf, nb), w(np, nb)
      INTEGER                                            :: i, info, j, phase, side
      REAL(KIND=dp)                                      :: objective(2), pairing, shift
      TYPE(upf_inverse_type)                             :: inverse

      DO phase = 1, 3
         DO j = 1, nb
            DO i = 1, nf
               chi(i, j) = CMPLX(SIN(REAL(i + 2*j, dp)), (phase - 1)*COS(REAL(i*j, dp)), dp)
               dchi(i, j) = 0.07_dp*CMPLX(COS(REAL(i + j, dp)), (phase - 1)*SIN(REAL(2*i + j, dp)), dp)
            END DO
         END DO
         DO j = 1, np
            DO i = 1, nf
               delta(i, j) = 0.12_dp*CMPLX(COS(REAL(i*j, dp)), (phase - 1)*SIN(REAL(i + j, dp)), dp)
               ddelta(i, j) = 0.03_dp*CMPLX(SIN(REAL(i + 2*j, dp)), (phase - 1)*COS(REAL(i*j, dp)), dp)
               projector(j, i) = 0.15_dp*CMPLX(SIN(REAL(i + j, dp)), (phase - 1)*COS(REAL(2*i + j, dp)), dp)
               dprojector(j, i) = 0.02_dp*CMPLX(COS(REAL(i + j, dp)), (phase - 1)*SIN(REAL(i*j, dp)), dp)
            END DO
         END DO
         IF (phase == 3) THEN
            ! A mixed NC/USPP frame retains the NC bra, with no NC reconstruction.
            delta(:, np) = CMPLX(0.0_dp, 0.0_dp, dp)
            ddelta(:, np) = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
         ! A non-Hermitian operator exposes an accidental conjugation/symmetrization.
         DO j = 1, nf
            DO i = 1, nf
               op(i, j) = CMPLX(0.1_dp*i - 0.05_dp*j, (phase - 1)*0.03_dp*(i + j), dp)
               dop(i, j) = CMPLX(0.02_dp*(i + j), (phase - 1)*0.01_dp*(i - j), dp)
            END DO
         END DO
         onsite = op(1:np, 1:np)*0.3_dp
         donsite = dop(1:np, 1:np)*0.4_dp
         bd = MATMUL(projector, delta)
         b = MATMUL(projector, chi)
         CALL upf_inverse_init(bd, inverse, info)
         IF (info /= 0 .OR. .NOT. inverse%ready) ERROR STOP 'Inverse factorization failed'
         CALL upf_inverse_project(inverse, b, w)
         CALL upf_inverse_basis(chi, delta, w, soft)
         projected = MATMUL(projector, soft)
         CALL check(MAXVAL(ABS(projected - w)), 'inverse projector identity')
         CALL check(MAXVAL(ABS(soft + MATMUL(delta, projected) - chi)), 'full reconstruction round trip')
         db = MATMUL(dprojector, chi) + MATMUL(projector, dchi)
         dk = MATMUL(dprojector, delta) + MATMUL(projector, ddelta)
         CALL upf_inverse_project_response(inverse, w, db, dk, dw)
         gw = chi(1:np, :) + CMPLX(0.13_dp, -0.09_dp, dp)*b
         CALL upf_inverse_project_adjoint(inverse, w, gw, gb, gk)
         pairing = REAL(SUM(CONJG(gb)*db) + SUM(CONJG(gk)*dk), dp)
         CALL check(ABS(pairing - REAL(SUM(CONJG(gw)*dw), dp)), 'inverse solve forward/adjoint pairing')
         CALL check(MAXVAL(ABS(gb + MATMUL(CONJG(TRANSPOSE(bd)), gb) - gw)), 'inverse conjugate solve')
         CALL upf_inverse_basis_response(dchi, delta, ddelta, w, dw, ds)
         gg = MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(op, chi))
         gd = MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(op, delta))
         dg = MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(op, chi))
         dd = MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(op, delta))
         CALL upf_inverse_operator(gg, gd, dg, dd, onsite, w, actual)
         reference = MATMUL(CONJG(TRANSPOSE(soft)), MATMUL(op, soft)) + &
                     MATMUL(CONJG(TRANSPOSE(projected)), MATMUL(onsite, projected))
         CALL check(MAXVAL(ABS(actual - reference)), 'inverse operator versus direct fields')
         dgg = MATMUL(CONJG(TRANSPOSE(dchi)), MATMUL(op, chi)) + &
               MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(dop, chi) + MATMUL(op, dchi))
         dgd = MATMUL(CONJG(TRANSPOSE(dchi)), MATMUL(op, delta)) + &
               MATMUL(CONJG(TRANSPOSE(chi)), MATMUL(dop, delta) + MATMUL(op, ddelta))
         ddg = MATMUL(CONJG(TRANSPOSE(ddelta)), MATMUL(op, chi)) + &
               MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(dop, chi) + MATMUL(op, dchi))
         ddd = MATMUL(CONJG(TRANSPOSE(ddelta)), MATMUL(op, delta)) + &
               MATMUL(CONJG(TRANSPOSE(delta)), MATMUL(dop, delta) + MATMUL(op, ddelta))
         CALL upf_inverse_operator_response(dgg, gd, dg, dd, onsite, w, dgd, ddg, ddd, donsite, dw, response)
         DO side = 1, 2
            shift = (2*side - 3)*step
            shifted_chi = chi + shift*dchi
            shifted_delta = delta + shift*ddelta
            shifted_p = projector + shift*dprojector
            shifted_op = op + shift*dop
            shifted_q = onsite + shift*donsite
            CALL upf_inverse_init(MATMUL(shifted_p, shifted_delta), inverse, info)
            IF (info /= 0) ERROR STOP 'Displaced inverse factorization failed'
            CALL upf_inverse_project(inverse, MATMUL(shifted_p, shifted_chi), w)
            objective(side) = REAL(SUM(CONJG(gw)*w), dp)
            CALL upf_inverse_basis(shifted_chi, shifted_delta, w, images(:, :, side))
            projected = MATMUL(shifted_p, images(:, :, side))
            sampled(:, :, side) = MATMUL(CONJG(TRANSPOSE(images(:, :, side))), &
                                         MATMUL(shifted_op, images(:, :, side))) + &
                                  MATMUL(CONJG(TRANSPOSE(projected)), MATMUL(shifted_q, projected))
         END DO
         CALL check(MAXVAL(ABS(ds - (images(:, :, 2) - images(:, :, 1))/(2*step))), 'inverse basis response', 1.e-9_dp)
         CALL check(MAXVAL(ABS(response - (sampled(:, :, 2) - sampled(:, :, 1))/(2*step))), &
                    'inverse operator response', 1.e-9_dp)
         CALL check(ABS(pairing - (objective(2) - objective(1))/(2*step)), 'inverse solve energy adjoint', 1.e-9_dp)
      END DO

      CALL upf_inverse_init(empty_q, inverse, info)
      IF (info /= 0 .OR. .NOT. inverse%ready) ERROR STOP 'Empty inverse failed'
      CALL upf_inverse_project(inverse, empty_b, empty_w)
      CALL upf_inverse_project_adjoint(inverse, empty_b, empty_b, empty_w, empty_q)
      CALL upf_inverse_basis(chi, empty_delta, empty_w, soft)
      CALL check(MAXVAL(ABS(soft - chi)), 'identity without reconstruction projectors')
      bd = CMPLX(0.0_dp, 0.0_dp, dp)
      bd(2, 2) = -1.0_dp
      CALL upf_inverse_init(bd, inverse, info)
      IF (info /= 2 .OR. inverse%ready) ERROR STOP 'Singular inverse accepted'
      bd(2, 2) = -1.0_dp + 1.e-12_dp
      CALL upf_inverse_init(bd, inverse, info, minimum_rcond=1.e-10_dp)
      IF (info /= np + 1 .OR. inverse%ready) ERROR STOP 'Ill-conditioned inverse accepted'
      bd(1, 1) = CMPLX(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
      CALL upf_inverse_init(bd, inverse, info)
      IF (info /= np + 2 .OR. inverse%ready) ERROR STOP 'Nonfinite inverse accepted'
   END SUBROUTINE check_inverse

! **************************************************************************************************
!> \brief NC original projectors need neither reference waves nor augmentation data.
! **************************************************************************************************
   SUBROUTINE check_nc_fields()
      REAL(dp)                                           :: displacement(3), gradient(3, 1), value(1)
      TYPE(atom_upfpot_type)                             :: pot
      TYPE(upf_radial_fields_type)                       :: beta, delta

      pot%pseudo_type = "NC"
      ALLOCATE (pot%r(7), pot%beta(7, 1), pot%lbeta(1))
      pot%r(:) = [0.0_dp, 0.2_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 3.0_dp]
      pot%lbeta = 0
      pot%beta(:, 1) = EXP(-pot%r**2)
      pot%beta(6:, 1) = 0.0_dp
      CALL upf_inverse_fields_init(pot, beta, delta)
      displacement = [0.5_dp, 0.0_dp, 0.0_dp]
      CALL upf_radial_fields_evaluate(beta, displacement, value)
      CALL check(ABS(value(1) - EXP(-0.25_dp)/SQRT(4.0_dp*pi)), 'original NC projector')
      CALL upf_radial_fields_evaluate(delta, displacement, value, gradient)
      CALL check(MAXVAL(ABS(value)) + MAXVAL(ABS(gradient)), 'zero NC reconstruction')
   END SUBROUTINE check_nc_fields

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_gaussian_fields()
      INTEGER, PARAMETER                                 :: nb = 11, nf = 5

      COMPLEX(dp) :: box_cell_gradient(nf, nb, 3, 3), dg(nf, nb, 3), dv(nf, nb), g(nf, nb, 3), &
         gss(nf, nb, 3, 2), laplace_samples(nf, nb, 2), other(nf, nb), phase, &
         reference_cell_gradient(nf, nb, 3, 3), small(2, nb), v(nf, nb), vs(nf, nb, 2)
      INTEGER :: axis, box_images(3, 27), column, ico, image, images(3, 3), ix, iy, iz, kernel, &
         point, row, side, translated_images(3, 3), unit
      REAL(dp) :: batch_gradient(3, 8, nf), batch_values(nf, 8), bloch(3), box_cell(3, 3), &
         cell(3, 3), center(3), cg(3, 8), cm(8), cp(8), cv(8), cx(3), dc(3, 3), dcenter(3), dk(3), &
         dpnt(3, nf), expected, gradient(nf, nb, 3), gs(nf, nb, 3, 2), hh(nf, nb, 3, 3), &
         lattice_gradient(3, 3, 8), lg(3, 8), lv(8), omega, radius, samples(nf, nb, 2), sg(3, 8), &
         shift, shifted_cell(3, 3), sv(8), value(nf, nb), width(2), x(3, nf), xp(3, nf)
      TYPE(gaussian_basis_workspace_type)                :: workspace
      TYPE(gaussian_coulomb_fields_type)                 :: coulomb, identity, long_range, &
                                                            periodic_fields, short_range, truncated
      TYPE(gto_basis_set_type), POINTER                  :: basis

      NULLIFY (basis)
      CALL init_orbital_pointers(3)
      CALL allocate_gto_basis_set(basis)
      basis%nset = 2
      basis%nsgf = nb
      ALLOCATE (basis%lmax(2), basis%npgf(2), basis%nsgf_set(2), basis%nshell(2), basis%l(2, 2), &
                basis%first_sgf(2, 2), basis%last_sgf(2, 2), basis%zet(2, 2), basis%sphi(40, nb))
      basis%lmax = [3, 1]
      basis%npgf = [2, 1]
      basis%nsgf_set = [8, 3]
      basis%nshell = [2, 1]
      basis%l = 0
      basis%l(:, 1) = [0, 3]
      basis%l(1, 2) = 1
      basis%first_sgf = 0
      basis%last_sgf = 0
      basis%first_sgf(:, 1) = [1, 2]
      basis%last_sgf(:, 1) = [1, 8]
      basis%first_sgf(1, 2) = 9
      basis%last_sgf(1, 2) = 11
      basis%zet = 0.0_dp
      basis%zet(:, 1) = [.4_dp, .9_dp]
      basis%zet(1, 2) = .7_dp
      basis%sphi = 0.0_dp
      basis%sphi(1, 1) = .6_dp
      basis%sphi(21, 1) = -.2_dp
      DO row = 2, 8
         DO ico = ncoset(2) + 1, ncoset(3)
            basis%sphi(ico, row) = .03_dp*SIN(REAL(ico*row, dp))
            basis%sphi(ico + 20, row) = -.02_dp*COS(REAL(ico + row, dp))
         END DO
      END DO
      DO row = 9, nb
         DO ico = 2, 4
            basis%sphi(ico, row) = .1_dp*SIN(REAL(ico*row, dp))
         END DO
      END DO
      x(:, 1) = 0.0_dp
      x(:, 2) = [.3_dp, 0.0_dp, 0.0_dp]
      x(:, 3) = [0.0_dp, -.7_dp, 0.0_dp]
      x(:, 4) = [.23_dp, .51_dp, -.4_dp]
      x(:, 5) = [-.6_dp, .2_dp, .8_dp]
      CALL gaussian_basis_fields_evaluate(basis, x, value, gradient, hh)
      CALL check(MAXVAL(ABS(value(:, 1) - (.6_dp*EXP(-.4_dp*SUM(x*x, DIM=1)) &
                                           - .2_dp*EXP(-.9_dp*SUM(x*x, DIM=1))))), 'native signed s contraction')
      DO axis = 1, 3
         DO side = 1, 2
            xp = x
            xp(axis, :) = xp(axis, :) + (2*side - 3)*step
            CALL gaussian_basis_fields_evaluate(basis, xp, samples(:, :, side), gs(:, :, :, side))
         END DO
         CALL check(MAXVAL(ABS(gradient(:, :, axis) - (samples(:, :, 2) - samples(:, :, 1))/(2*step))), &
                    'contracted Gaussian point gradient', 2.e-8_dp)
         CALL check(MAXVAL(ABS(hh(:, :, :, axis) - (gs(:, :, :, 2) - gs(:, :, :, 1))/(2*step))), &
                    'contracted Gaussian origin/axis Hessian', 2.e-7_dp)
      END DO
      cell = RESHAPE([2.3_dp, .1_dp, .2_dp, .2_dp, 2.7_dp, -.1_dp, .1_dp, .3_dp, 2.1_dp], [3, 3])
      center = [.1_dp, -.2_dp, .3_dp]
      images = RESHAPE([0, 0, 0, 1, -1, 0, -1, 0, 1], [3, 3])
      bloch = [.23_dp, -.17_dp, .11_dp]
      dc = .03_dp*cell
      dcenter = [.07_dp, -.02_dp, .01_dp]
      dpnt = .02_dp*x
      dk = [.03_dp, .02_dp, -.01_dp]
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, v, g, dv, dg, dpnt, dcenter, dc, dk)
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, vs(:, :, 1), gss(:, :, :, 1), &
                                          vs(:, :, 2), gss(:, :, :, 2), dpnt, dcenter, dc, dk, workspace=workspace)
      CALL check(MAX(MAXVAL(ABS(vs(:, :, 1) - v)), MAXVAL(ABS(vs(:, :, 2) - dv))), &
                 'reused Gaussian value and joint response')
      CALL check(MAX(MAXVAL(ABS(gss(:, :, :, 1) - g)), MAXVAL(ABS(gss(:, :, :, 2) - dg))), &
                 'reused Gaussian gradient and Hessian response')
      CALL gaussian_basis_fields_periodic(basis, x(:, :2), center, cell, images, bloch, small, workspace=workspace)
      CALL check(MAXVAL(ABS(small - v(:2, :))), 'resized Gaussian value-only workspace')
      DO side = 1, 2
         shift = (2*side - 3)*step
         CALL gaussian_basis_fields_periodic(basis, x + shift*dpnt, center + shift*dcenter, cell + shift*dc, &
                                             images, bloch + shift*dk, vs(:, :, side), gss(:, :, :, side))
      END DO
      CALL check(MAXVAL(ABS(dv - (vs(:, :, 2) - vs(:, :, 1))/(2*step))), 'native Gaussian Bloch joint response', 2.e-8_dp)
     CALL check(MAXVAL(ABS(dg - (gss(:, :, :, 2) - gss(:, :, :, 1))/(2*step))), 'native Gaussian Bloch gradient response', 2.e-7_dp)
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, v, g, dv, dg, &
                                          reduced_k_response=dk, laplacian_response=other)
      DO side = 1, 2
         shift = (2*side - 3)*step
         CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch + shift*dk, &
                                             vs(:, :, side), gss(:, :, :, side), laplacian=laplace_samples(:, :, side))
      END DO
      CALL check(MAXVAL(ABS(dv - (vs(:, :, 2) - vs(:, :, 1))/(2*step))), 'Gaussian phase-only value response', 2.e-8_dp)
      CALL check(MAXVAL(ABS(dg - (gss(:, :, :, 2) - gss(:, :, :, 1))/(2*step))), 'Gaussian phase-only gradient response', 2.e-8_dp)
      CALL check(MAXVAL(ABS(other - (laplace_samples(:, :, 2) - laplace_samples(:, :, 1))/(2*step))), &
                 'Gaussian phase-only Laplacian response', 2.e-8_dp)
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, -bloch, other, workspace=workspace)
      CALL check(MAXVAL(ABS(other - CONJG(v))), 'native Gaussian Bloch time reversal')
      DO image = 1, 3
         translated_images(:, image) = images(:, image) - [1, 0, 0]
      END DO
      CALL gaussian_basis_fields_periodic(basis, x, center + cell(:, 1), cell, translated_images, bloch, other)
      CALL check(MAXVAL(ABS(other - EXP(CMPLX(0.0_dp, -2*pi*bloch(1), dp))*v)), 'native Gaussian lattice representative')
      CALL gaussian_coulomb_fields_init(3)
      CALL gaussian_coulomb_fields_prepare(basis, 1, coulomb)
      CALL gaussian_coulomb_fields_prepare(basis, 1, identity, identity=.TRUE.)
      expected = 0.0_dp
      DO point = 1, nf
         CALL gaussian_coulomb_fields_evaluate(identity, x(:, point), cv, cg)
         expected = MAX(expected, MAXVAL(ABS(cv - value(point, :8))), &
                        MAXVAL(ABS(cg - TRANSPOSE(gradient(point, :8, :)))))
      END DO
      CALL check(expected, 'overlap RI field and independent Cartesian Gaussian gradient')
      CALL gaussian_coulomb_fields_evaluate_batch(identity, x, batch_values, batch_gradient)
      CALL check(MAXVAL(ABS(batch_values - value(:, :8))), 'batched overlap RI fields')
      DO point = 1, nf
         CALL check(MAXVAL(ABS(batch_gradient(:, :, point) - TRANSPOSE(gradient(point, :8, :)))), &
                    'batched overlap RI field gradients')
      END DO
      CALL gaussian_coulomb_fields_evaluate_batch(identity, x, batch_values)
      CALL check(MAXVAL(ABS(batch_values - value(:, :8))), 'batched value-only overlap RI fields')
      box_cell = 0.0_dp
      DO axis = 1, 3
         box_cell(axis, axis) = 2.0_dp + 0.3_dp*REAL(axis, dp)
      END DO
      image = 0
      DO iz = -1, 1
      DO iy = -1, 1
      DO ix = -1, 1
         image = image + 1
         box_images(:, image) = [ix, iy, iz]
      END DO
      END DO
      END DO
      CALL gaussian_basis_fields_periodic(basis, x, center, box_cell, box_images, bloch, v, g, &
                                          cell_gradient=box_cell_gradient)
      other = CMPLX(0.0_dp, 0.0_dp, dp)
      dg = CMPLX(0.0_dp, 0.0_dp, dp)
      reference_cell_gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      dv = CMPLX(0.0_dp, 0.0_dp, dp)
      gss(:, :, :, 1) = CMPLX(0.0_dp, 0.0_dp, dp)
      DO image = 1, SIZE(box_images, 2)
         xp = x - SPREAD(center + MATMUL(box_cell, REAL(box_images(:, image), dp)), 2, nf)
         CALL gaussian_basis_fields_evaluate(basis, xp, value, gradient, hh)
         phase = EXP(CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(bloch, REAL(box_images(:, image), dp)), dp))
         other = other + phase*value
         dg = dg + phase*gradient
         gss(:, :, :, 1) = gss(:, :, :, 1) + &
                           CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(dk, REAL(box_images(:, image), dp)), dp)*phase*gradient
         dv = dv + CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(dk, REAL(box_images(:, image), dp)), dp)*phase*value
         DO axis = 1, 3
            dv = dv + phase*gradient(:, :, axis)*SPREAD(dpnt(axis, :) - dcenter(axis) - &
                                                        DOT_PRODUCT(dc(axis, :), REAL(box_images(:, image), dp)), 2, nb)
         END DO
         DO axis = 1, 3
            DO column = 1, 3
               gss(:, :, axis, 1) = gss(:, :, axis, 1) + phase*hh(:, :, axis, column)* &
                                    SPREAD(dpnt(column, :) - dcenter(column) - &
                                           DOT_PRODUCT(dc(column, :), REAL(box_images(:, image), dp)), 2, nb)
            END DO
         END DO
         DO column = 1, 3
            reference_cell_gradient(:, :, :, column) = reference_cell_gradient(:, :, :, column) - &
                                                       phase*gradient*REAL(box_images(column, image), dp)
         END DO
      END DO
      CALL check(MAXVAL(ABS(v - other)) + MAXVAL(ABS(g - dg)), 'factored Gaussian value and spatial gradient')
      CALL check(MAXVAL(ABS(box_cell_gradient - reference_cell_gradient)), 'factored Gaussian full cell gradient')
      CALL gaussian_basis_fields_periodic(basis, x, center, box_cell, box_images, bloch, v, response=other, &
                                          gradient_response=gss(:, :, :, 2), point_response=dpnt, center_response=dcenter, &
                                          cell_response=dc, reduced_k_response=dk)
      CALL check(MAXVAL(ABS(gss(:, :, :, 2) - gss(:, :, :, 1))), 'factored Gaussian joint gradient response')
      CALL gaussian_basis_fields_periodic(basis, x, center, box_cell, box_images, bloch, v, &
                                          gradient_response=gss(:, :, :, 2), point_response=dpnt, center_response=dcenter, &
                                          cell_response=dc, reduced_k_response=dk)
      CALL check(MAXVAL(ABS(gss(:, :, :, 2) - gss(:, :, :, 1))), 'factored Gaussian gradient-only joint response')
      CALL check(MAXVAL(ABS(other - dv)), 'factored Gaussian joint point center cell and Bloch response')
      dv = CMPLX(0.0_dp, 0.0_dp, dp)
      DO axis = 1, 3
         dv = dv - dcenter(axis)*dg(:, :, axis)
      END DO
      CALL gaussian_basis_fields_periodic(basis, x, center, box_cell, box_images, bloch, v, &
                                          response=other, center_response=dcenter)
      CALL check(MAXVAL(ABS(other - dv)), 'factored Gaussian center-only response')
      DO column = 1, 3
         DO axis = 1, 3
            DO side = 1, 2
               shifted_cell = box_cell
               shifted_cell(axis, column) = shifted_cell(axis, column) + REAL(2*side - 3, dp)*step
               CALL gaussian_basis_fields_periodic(basis, x, center, shifted_cell, box_images, bloch, vs(:, :, side))
            END DO
            CALL check(MAXVAL(ABS((vs(:, :, 2) - vs(:, :, 1))/(2*step) - box_cell_gradient(:, :, axis, column))), &
                       'factored Gaussian diagonal and shear cell differences', 2.e-8_dp)
         END DO
      END DO
      ! With r^2 <= 5, image 1 contributes everywhere, image 2 nowhere and image 3 only at the last point.
      CALL gaussian_basis_fields_evaluate(basis, x - SPREAD(center, 2, nf), value, gradient)
      xp(:, nf) = x(:, nf) - center - MATMUL(cell, REAL(images(:, 3), dp))
      samples(:, :, 1) = 0.0_dp
      gs(:, :, :, 1) = 0.0_dp
      CALL gaussian_basis_fields_evaluate(basis, xp(:, nf:nf), samples(nf:nf, :, 1), gs(nf:nf, :, :, 1))
      CALL gaussian_basis_fields_periodic(basis, x, center, cell, images, bloch, v, g, dv, dg, &
                                          reduced_k_response=dk, cutoff_squared=5.0_dp)
      phase = EXP(CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(bloch, REAL(images(:, 3), dp)), dp))
      CALL check(MAXVAL(ABS(v - value - phase*samples(:, :, 1))), 'screened Gaussian Bloch sum')
      CALL check(MAXVAL(ABS(g - gradient - phase*gs(:, :, :, 1))), 'screened Gaussian Bloch gradient')
      phase = phase*CMPLX(0.0_dp, 2*pi*DOT_PRODUCT(dk, REAL(images(:, 3), dp)), dp)
      CALL check(MAXVAL(ABS(dv - phase*samples(:, :, 1))), 'screened Gaussian phase response')
      CALL check(MAXVAL(ABS(dg - phase*gs(:, :, :, 1))), 'screened Gaussian gradient phase response')
      CALL deallocate_gto_basis_set(basis)
      omega = .31_dp
      width = SQRT([.4_dp, .9_dp]*omega**2/([.4_dp, .9_dp] + omega**2))
      long_range = coulomb
      short_range = coulomb
      CALL gaussian_coulomb_fields_screen(long_range, omega, .FALSE.)
      CALL gaussian_coulomb_fields_screen(short_range, omega, .TRUE.)
      DO point = 1, 3
         cx = [SQRT(12.0_dp/.4_dp)*REAL(point - 1, dp), 0.0_dp, 0.0_dp]
         CALL gaussian_coulomb_fields_evaluate(coulomb, cx, cv, cg)
         CALL gaussian_coulomb_fields_evaluate(long_range, cx, lv, lg)
         CALL gaussian_coulomb_fields_evaluate(short_range, cx, sv, sg)
         CALL check(MAXVAL(ABS(lv + sv - cv)), 'Gaussian screened potential partition')
         CALL check(MAXVAL(ABS(lg + sg - cg)), 'Gaussian screened gradient partition')
         radius = SQRT(SUM(cx**2))
         IF (radius == 0.0_dp) THEN
            CALL check(ABS(cv(1) - 2*pi*(.6_dp/.4_dp - .2_dp/.9_dp)), 'Gaussian Coulomb origin')
            expected = 2*pi*(.6_dp*width(1)/.4_dp**1.5_dp - .2_dp*width(2)/.9_dp**1.5_dp)
         ELSE
            CALL check(ABS(cv(1) - pi**1.5_dp*(.6_dp*ERF(SQRT(.4_dp)*radius)/.4_dp**1.5_dp &
                                               - .2_dp*ERF(SQRT(.9_dp)*radius)/.9_dp**1.5_dp)/radius), &
                       'Signed Gaussian Coulomb tail')
            expected = pi**1.5_dp*(.6_dp*ERF(width(1)*radius)/.4_dp**1.5_dp &
                                   - .2_dp*ERF(width(2)*radius)/.9_dp**1.5_dp)/radius
         END IF
         CALL check(ABS(lv(1) - expected), 'Signed Gaussian erf potential')
         DO axis = 1, 3
            cx(axis) = cx(axis) + step
            CALL gaussian_coulomb_fields_evaluate(coulomb, cx, cp)
            cx(axis) = cx(axis) - 2*step
            CALL gaussian_coulomb_fields_evaluate(coulomb, cx, cm)
            cx(axis) = cx(axis) + step
            CALL check(MAXVAL(ABS((cp - cm)/(2*step) - cg(axis, :))), 'Gaussian Coulomb gradient', 2.e-8_dp)
            cx(axis) = cx(axis) + step
            CALL gaussian_coulomb_fields_evaluate(long_range, cx, cp)
            cx(axis) = cx(axis) - 2*step
            CALL gaussian_coulomb_fields_evaluate(long_range, cx, cm)
            cx(axis) = cx(axis) + step
            CALL check(MAXVAL(ABS((cp - cm)/(2*step) - lg(axis, :))), 'Gaussian erf gradient', 2.e-8_dp)
            cx(axis) = cx(axis) + step
            CALL gaussian_coulomb_fields_evaluate(short_range, cx, cp)
            cx(axis) = cx(axis) - 2*step
            CALL gaussian_coulomb_fields_evaluate(short_range, cx, cm)
            cx(axis) = cx(axis) + step
            CALL check(MAXVAL(ABS((cp - cm)/(2*step) - sg(axis, :))), 'Gaussian erfc gradient', 2.e-8_dp)
         END DO
      END DO
      CALL check_atomic_projectors(comm)
      unit = -1
      IF (comm%mepos == 0) CALL open_file(file_name='t_c_g.dat', unit_number=unit)
      CALL init_truncated(3, unit, comm%mepos, comm)
      IF (comm%mepos == 0) CALL close_file(unit)
      truncated = coulomb
      CALL gaussian_coulomb_fields_truncate(truncated, 2.3_dp)
      xp = x
      xp(:, nf) = [SQRT(24.0_dp/.4_dp), 0.0_dp, 0.0_dp]
      DO kernel = 1, 4
         periodic_fields = coulomb
         IF (kernel == 2) periodic_fields = short_range
         IF (kernel == 3) periodic_fields = truncated
         IF (kernel == 4) periodic_fields = long_range
         CALL gaussian_coulomb_fields_evaluate_batch(periodic_fields, xp, batch_values, batch_gradient)
         DO point = 1, nf
            CALL gaussian_coulomb_fields_evaluate(periodic_fields, xp(:, point), cv, cg)
            CALL check(MAXVAL(ABS(batch_values(point, :) - cv)) + MAXVAL(ABS(batch_gradient(:, :, point) - cg)), &
                       'batched interaction fields and gradients')
         END DO
         CALL gaussian_coulomb_fields_evaluate_batch(periodic_fields, xp, batch_values)
         DO point = 1, nf
            CALL gaussian_coulomb_fields_evaluate(periodic_fields, xp(:, point), cv)
            CALL check(MAXVAL(ABS(batch_values(point, :) - cv)), 'batched value-only interaction fields')
         END DO
      END DO
      DO point = 1, 4
         cx = REAL(point - 1, dp)*[1.15_dp, .13_dp, .07_dp]
         radius = NORM2(cx)
         CALL gaussian_coulomb_fields_evaluate(truncated, cx, sv, sg)
         IF (radius == 0.0_dp) THEN
            expected = 2*pi*(.6_dp*(1 - EXP(-.4_dp*2.3_dp**2))/.4_dp - &
                             .2_dp*(1 - EXP(-.9_dp*2.3_dp**2))/.9_dp)
         ELSE
            expected = pi**1.5_dp/(2*radius)* &
                       (.6_dp*(2*ERF(SQRT(.4_dp)*radius) + ERF(SQRT(.4_dp)*(2.3_dp - radius)) - &
                               ERF(SQRT(.4_dp)*(2.3_dp + radius)))/.4_dp**1.5_dp - &
                        .2_dp*(2*ERF(SQRT(.9_dp)*radius) + ERF(SQRT(.9_dp)*(2.3_dp - radius)) - &
                               ERF(SQRT(.9_dp)*(2.3_dp + radius)))/.9_dp**1.5_dp)
         END IF
         CALL check(ABS(sv(1) - expected), 'Signed truncated Gaussian potential', 3.e-8_dp)
         DO axis = 1, 3
            cx(axis) = cx(axis) + step
            CALL gaussian_coulomb_fields_evaluate(truncated, cx, cp)
            cx(axis) = cx(axis) - 2*step
            CALL gaussian_coulomb_fields_evaluate(truncated, cx, cm)
            cx(axis) = cx(axis) + step
            CALL check(MAXVAL(ABS((cp - cm)/(2*step) - sg(axis, :))), 'Truncated Gaussian gradient', 2.e-8_dp)
         END DO
      END DO
      long_range = coulomb
      CALL gaussian_coulomb_fields_truncate(long_range, 100.0_dp)
      CALL gaussian_coulomb_fields_evaluate(long_range, cx, lv, lg)
      CALL gaussian_coulomb_fields_evaluate(coulomb, cx, cv, cg)
      CALL check(MAXVAL(ABS(lv - cv)) + MAXVAL(ABS(lg - cg)), 'Truncated Gaussian full-Coulomb limit', 3.e-12_dp)
      DO kernel = 1, 2
         periodic_fields = short_range
         IF (kernel == 2) periodic_fields = truncated
         cx = [.23_dp, -.41_dp, .37_dp]
         CALL gaussian_coulomb_fields_periodic(periodic_fields, cx, cell, images, sv, sg, lattice_gradient)
         cv = 0.0_dp
         DO image = 1, SIZE(images, 2)
            CALL gaussian_coulomb_fields_evaluate(periodic_fields, cx - MATMUL(cell, REAL(images(:, image), dp)), cp)
            cv = cv + cp
         END DO
         CALL check(MAXVAL(ABS(sv - cv)), 'Gaussian auxiliary image ordering')
         DO column = 1, 3
            DO axis = 1, 3
               shifted_cell = cell
               shifted_cell(axis, column) = shifted_cell(axis, column) + step
               CALL gaussian_coulomb_fields_periodic(periodic_fields, cx, shifted_cell, images, cp)
               shifted_cell(axis, column) = shifted_cell(axis, column) - 2*step
               CALL gaussian_coulomb_fields_periodic(periodic_fields, cx, shifted_cell, images, cm)
               CALL check(MAXVAL(ABS((cp - cm)/(2*step) - lattice_gradient(axis, column, :))), &
                          'Gaussian auxiliary cell gradient', 2.e-8_dp)
            END DO
         END DO
         CALL gaussian_coulomb_fields_periodic(periodic_fields, cx + cell(:, 1), cell, images + &
                                               SPREAD([1, 0, 0], 2, SIZE(images, 2)), cp)
         CALL check(MAXVAL(ABS(cp - sv)), 'Gaussian auxiliary lattice representative')
         CALL gaussian_coulomb_fields_periodic(periodic_fields, cx, cell, images(:, :0), cp, lg, lattice_gradient)
         CALL check(MAXVAL(ABS(cp)) + MAXVAL(ABS(lg)) + MAXVAL(ABS(lattice_gradient)), 'Empty auxiliary image sum')
      END DO
      long_range = coulomb
      short_range = coulomb
      CALL gaussian_coulomb_fields_screen(long_range, 0.0_dp, .FALSE.)
      CALL gaussian_coulomb_fields_screen(short_range, 0.0_dp, .TRUE.)
      CALL gaussian_coulomb_fields_evaluate(long_range, cx, lv, lg)
      CALL gaussian_coulomb_fields_evaluate(short_range, cx, sv, sg)
      CALL gaussian_coulomb_fields_evaluate(coulomb, cx, cv, cg)
      CALL check(MAXVAL(ABS(lv)) + MAXVAL(ABS(lg)), 'Zero-screening erf field')
      CALL check(MAXVAL(ABS(sv - cv)) + MAXVAL(ABS(sg - cg)), 'Zero-screening erfc field')
      CALL free_C0()
   END SUBROUTINE check_gaussian_fields

! **************************************************************************************************
!> \brief ...
!> \param value ...
!> \param label ...
!> \param tolerance ...
! **************************************************************************************************
   SUBROUTINE check(value, label, tolerance)
      REAL(KIND=dp), INTENT(IN)                          :: value
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: tolerance

      REAL(KIND=dp)                                      :: tol

      tol = 2.e-12_dp
      IF (PRESENT(tolerance)) tol = tolerance
      max_error = MAX(max_error, value)
      IF (.NOT. ieee_is_finite(value) .OR. value > tol) THEN
         WRITE (*, *) TRIM(label), value, tol
         ERROR STOP 'Inverse primitive mismatch'
      END IF
   END SUBROUTINE check
END PROGRAM upf_inverse_unittest

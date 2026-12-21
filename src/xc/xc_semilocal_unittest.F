!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM xc_semilocal_unittest
   USE ieee_arithmetic, ONLY: ieee_is_finite
   USE input_cp2k_xc, ONLY: create_xc_fun_section, create_xc_section
   USE input_section_types, ONLY: section_get_rval, &
                                  section_release, &
                                  section_type, &
                                  section_vals_create, &
                                  section_vals_get_subs_vals, &
                                  section_vals_release, &
                                  section_vals_type, &
                                  section_vals_val_set
   USE kinds, ONLY: dp
   USE libcp2k, ONLY: cp2k_finalize, &
                      cp2k_init
   USE mathconstants, ONLY: pi
   USE skala_density_constraints, ONLY: skala_density_constraints_type, skala_density_constraints_set, &
                                        skala_density_constraints_reset, skala_fft_domain, skala_last_sample_domain, &
                                        skala_background_domain, skala_density_jumps_begin, skala_density_jumps_finish, &
                                        skala_density_samples_begin, skala_density_samples_end, &
                                        skala_density_samples_generation, skala_density_constraints_clear_selection
   USE xc_atom, ONLY: xc_rho_set_atom_update, fill_rho_set, vxc_of_r_new, xc_2nd_deriv_of_r
   USE xc_derivative_desc, ONLY: deriv_norm_drho, &
                                 deriv_norm_drhoa, &
                                 deriv_norm_drhob, &
                                 deriv_rho, &
                                 deriv_rhoa, &
                                 deriv_rhob, &
                                 deriv_tau
   USE xc_derivative_set_types, ONLY: xc_derivative_set_type, &
                                      xc_dset_create, &
                                      xc_dset_get_derivative, &
                                      xc_dset_release
   USE xc_derivative_types, ONLY: xc_derivative_get, &
                                  xc_derivative_type
   USE xc_derivatives, ONLY: xc_functional_get_info, &
                             xc_functionals_eval, &
                             xc_functionals_get_needs, xc_functionals_select_floor_limits, xc_functionals_spin_floors, &
                             xc_functionals_collect_floor_jumps, xc_functionals_floor_jumps_available
   USE xc_input_constants, ONLY: xc_pbe_orig, &
                                 xc_pbe_rev, &
                                 xc_pbe_sol
   USE xc_pbe, ONLY: pbe_spin_density_floor
   USE xc_pade, ONLY: pade_info
   USE xc_rho_cflags_types, ONLY: xc_rho_cflags_type
   USE xc_rho_set_types, ONLY: xc_rho_set_create, &
                               xc_rho_set_release, &
                               xc_rho_set_type
#if defined (__LIBXC)
   USE xc_derivative_desc, ONLY: deriv_gamma, deriv_gamma_aa, deriv_gamma_ab, deriv_gamma_bb, &
                                 deriv_tau_a, &
                                 deriv_tau_b
   USE qs_upf_inverse_xc, ONLY: qs_upf_inverse_xc_field_kernel
   USE xc_libxc, ONLY: libxc_density_floor, libxc_spin_polarized_eval, &
                       libxc_spin_unpolarized_eval
#endif
#if defined (__LIBTORCH)
   USE torch_api, ONLY: torch_tensor_type, torch_tensor_from_array, torch_tensor_weighted_sum, &
                        torch_tensor_hessian_product3, torch_tensor_backward_scalar, torch_tensor_grad, &
                        torch_tensor_data_ptr, torch_tensor_narrow, torch_tensor_release, torch_use_cuda
#endif

   IMPLICIT NONE
   INTEGER, PARAMETER :: labels(5) = [deriv_rhoa, deriv_rhob, deriv_norm_drho, deriv_norm_drhoa, deriv_norm_drhob]
   INTEGER, PARAMETER :: variants(3) = [xc_pbe_orig, xc_pbe_rev, xc_pbe_sol]
   TYPE(section_type), POINTER :: specification
   TYPE(section_vals_type), POINTER :: functional
   INTEGER :: axis, configuration, spin, variant
   REAL(dp) :: energy, gradient(5), hessian(5, 5), minus, plus, gm(5), gp(5), scratch(5, 5), &
               step, trial(5), x(5), energy_error, hessian_error

   CALL cp2k_init()
   CALL check_pade_metadata()
   CALL check_cartesian_kernel()
   NULLIFY (specification, functional)
   CALL create_xc_fun_section(specification)
   CALL section_vals_create(functional, specification)
   CALL section_vals_val_set(functional, 'PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
   energy_error = 0.0_dp
   hessian_error = 0.0_dp
   DO variant = 1, SIZE(variants)
      CALL section_vals_val_set(functional, 'PBE%PARAMETRIZATION', i_val=variants(variant))
      DO configuration = 1, 3
         DO spin = 1, 2
            IF (configuration == 1 .AND. spin == 2) CYCLE
            x = [0.4_dp, 0.2_dp, 0.3_dp, 0.2_dp, 0.25_dp]
            IF (configuration == 2) x(spin) = -0.1_dp
            IF (configuration == 3) x(spin) = 1.e-13_dp
            CALL evaluate(x, energy, gradient, hessian)
            DO axis = 1, 5
               step = 1.e-5_dp
               IF (configuration == 3 .AND. axis == spin) step = 1.e-14_dp
               trial = x
               trial(axis) = x(axis) + step
               CALL evaluate(trial, plus, gp, scratch)
               trial(axis) = x(axis) - step
               CALL evaluate(trial, minus, gm, scratch)
               energy_error = MAX(energy_error, ABS((plus - minus)/(2.0_dp*step) - gradient(axis)))
               hessian_error = MAX(hessian_error, MAXVAL(ABS((gp - gm)/(2.0_dp*step) - hessian(:, axis))))
            END DO
         END DO
      END DO
   END DO
   WRITE (*, '(A,2ES15.6)') 'PBE spin-floor first/second derivative errors:', energy_error, hessian_error
   IF (energy_error > 2.e-8_dp) ERROR STOP 'PBE potential is not the derivative of its clamped-density energy'
   IF (hessian_error > 2.e-7_dp) ERROR STOP 'PBE kernel is not the derivative of its clamped-density potential'
   CALL check_pbe_floor_limits()
   CALL check_xc_floor_selection()
   CALL section_vals_val_set(functional, 'PBE%_SECTION_PARAMETERS_', l_val=.FALSE.)
   CALL section_vals_val_set(functional, 'TPSS%_SECTION_PARAMETERS_', l_val=.TRUE.)
   CALL check_tpss_zero_gradient()
   CALL section_vals_val_set(functional, 'TPSS%_SECTION_PARAMETERS_', l_val=.FALSE.)
   CALL section_vals_release(functional)
   CALL section_vals_create(functional, specification)
   CALL section_vals_val_set(functional, 'XWPBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
   CALL check_xwpbe_limits()
   CALL check_xwpbe_second_derivatives()
   CALL section_vals_val_set(functional, 'XWPBE%_SECTION_PARAMETERS_', l_val=.FALSE.)
#if defined (__LIBXC)
   CALL check_libxc_tau_projection()
   CALL check_libxc_c2_window()
   CALL check_libxc_c2_rounding()
   CALL check_libxc_individual_floor()
   CALL check_libxc_floor_limits()
   CALL check_libxc_spin_powers()
#endif
#if defined (__LIBTORCH)
   CALL check_model_field_response()
#endif
   CALL section_vals_release(functional)
   CALL section_release(specification)
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Check that the functional dispatcher forwards PADE derivative availability for both spins.
! **************************************************************************************************
   SUBROUTINE check_pade_metadata()
      INTEGER                                            :: direct_order, reported_order, spin_case
      TYPE(section_type), POINTER                        :: definition
      TYPE(section_vals_type), POINTER                   :: combination, component

      NULLIFY (definition, combination, component)
      CALL create_xc_fun_section(definition)
      CALL section_vals_create(combination, definition)
      CALL section_vals_val_set(combination, 'PADE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      component => section_vals_get_subs_vals(combination, 'PADE')
      DO spin_case = 1, 2
         direct_order = -1
         reported_order = -2
         CALL pade_info(lsd=spin_case == 2, max_deriv=direct_order)
         CALL xc_functional_get_info(component, lsd=spin_case == 2, max_deriv=reported_order)
         IF (reported_order /= direct_order .OR. reported_order < 2) THEN
            ERROR STOP 'PADE derivative availability differs from the native functional'
         END IF
      END DO
      CALL section_vals_release(combination)
      CALL section_release(definition)
   END SUBROUTINE check_pade_metadata

! **************************************************************************************************
!> \brief Check Cartesian XC kernels at zero gradients and the TPSS iso-orbital boundary.
! **************************************************************************************************
   SUBROUTINE check_cartesian_kernel()
      REAL(dp), PARAMETER :: iso_drho(2) = [-0.014668019976782638_dp, 0.00456205224006841_dp], &
         iso_dtau(2) = [-0.00565294859952081_dp, -0.002661714548905217_dp], &
         iso_rho(2) = [0.024588959233318015_dp, 0.02458895923331792_dp], &
         iso_tau = 0.03126982337307299_dp, step = 1.e-4_dp

      INTEGER                                            :: bounds(2, 3), configuration, ns, spin, &
                                                            trial
      REAL(dp)                                           :: center_gradient, energies(2), energy, &
                                                            error, gradient_scale, trial_step
      REAL(dp), ALLOCATABLE :: direction(:, :, :, :), grad(:, :, :, :), original(:, :, :, :), &
         rho(:, :, :), samples(:, :, :), tau(:, :, :), weights(:, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: vn(:, :, :), vt(:, :, :)
      REAL(dp), POINTER                                  :: vg(:, :, :, :)
      TYPE(section_type), POINTER                        :: definition
      TYPE(section_vals_type), POINTER                   :: combination, xc
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: delta, fields

      error = 0.0_dp
      DO configuration = 1, 5
#if !defined (__LIBXC)
         IF (configuration == 3 .OR. configuration == 5) CYCLE
#endif
         ns = MIN(configuration, 2)
         IF (configuration == 4) ns = 1
         NULLIFY (definition, xc, combination)
         CALL create_xc_section(definition)
         CALL section_vals_create(xc, definition)
         IF (configuration == 3) THEN
            CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%MGGA_X_R2SCAN%_SECTION_PARAMETERS_', l_val=.TRUE.)
            CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%MGGA_C_R2SCAN%_SECTION_PARAMETERS_', l_val=.TRUE.)
         ELSE IF (configuration == 5) THEN
            CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%MGGA_C_TPSS%_SECTION_PARAMETERS_', l_val=.TRUE.)
         ELSE
            CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
            IF (configuration == 4) THEN
               CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%PBE%PARAMETRIZATION', i_val=xc_pbe_sol)
            END IF
         END IF
         combination => section_vals_get_subs_vals(xc, 'XC_FUNCTIONAL')
         needs = xc_functionals_get_needs(combination, ns == 2, calc_potential=.TRUE.)
         bounds = 1
         ALLOCATE (rho(1, 1, ns), grad(4, 1, 1, ns), direction(4, 1, 1, ns), original(4, 1, 1, ns), &
                   tau(1, 1, ns), weights(1, 1), samples(4, ns, 3), vn(1, 1, ns), vt(1, 1, ns), vg(3, 1, 1, ns))
         weights = 1.0_dp
         tau = 0.0_dp
         original = 0.0_dp
         direction = 0.0_dp
         direction(1:3, 1, 1, 1) = [0.017_dp, -0.019_dp, 0.023_dp]
         IF (configuration == 2) THEN
            original(1:3, 1, 1, 1) = [0.01_dp, 0.02_dp, -0.015_dp]
            original(1:3, 1, 1, 2) = -original(1:3, 1, 1, 1)
         END IF
         IF (configuration == 5) THEN
            ! Per-spin tau projects onto tau_W. The total iso-orbital ratio then
            ! reaches one, where roundoff must preserve the physical derivative.
            original(1:3, 1, 1, 1) = [-0.08534449161641214_dp, -0.005430706214988238_dp, -0.009593180114248362_dp]
            original(1:3, 1, 1, 2) = [-0.0853444916164123_dp, -0.005430706214988212_dp, -0.00959318011424829_dp]
         END IF
         IF (ns == 2) THEN
            direction(1:3, 1, 1, 2) = [-0.011_dp, 0.013_dp, 0.007_dp]
         END IF
         IF (configuration == 5) THEN
            direction(1:3, 1, 1, 1) = [-0.02179654789805297_dp, 0.0030660712011541004_dp, 0.005217556783912998_dp]
            direction(1:3, 1, 1, 2) = [-0.0020480873856408184_dp, -0.000417406123067801_dp, -0.0007553685436135118_dp]
         END IF
         gradient_scale = section_get_rval(xc, 'GRADIENT_CUTOFF')
         IF (configuration == 4) THEN
            original(1:3, 1, 1, 1) = [0.25_dp*gradient_scale, 0.0_dp, 0.0_dp]
            direction = 0.0_dp
            direction(1, 1, 1, 1) = gradient_scale
         END IF
         DO spin = 1, ns
            direction(4, 1, 1, spin) = NORM2(direction(1:3, 1, 1, spin))
         END DO
         CALL xc_rho_set_create(delta, bounds, rho_cutoff=section_get_rval(xc, 'DENSITY_CUTOFF'), &
                                drho_cutoff=section_get_rval(xc, 'GRADIENT_CUTOFF'), tau_cutoff=section_get_rval(xc, 'TAU_CUTOFF'))
         CALL xc_rho_set_atom_update(delta, needs, ns, bounds)
         rho = 0.0_dp
         IF (configuration == 5) THEN
            rho(1, 1, :) = iso_drho
            tau(1, 1, :) = iso_dtau
         END IF
         CALL fill_rho_set(delta, ns == 2, ns, needs, rho, direction, tau, 1, 1)
         rho = 0.4_dp
         IF (ns == 2) rho(1, 1, :) = [0.25_dp, 0.15_dp]
         IF (configuration == 4) rho = 100.0_dp*section_get_rval(xc, 'DENSITY_CUTOFF')
         IF (configuration == 3) tau = 0.06_dp
         IF (configuration == 5) THEN
            rho(1, 1, :) = iso_rho
            tau = iso_tau
         END IF
         DO trial = 0, 2
            trial_step = 0.0_dp
            IF (trial == 1) trial_step = step
            IF (trial == 2) trial_step = -step
            grad(:, :, :, :) = original
            grad(1:3, :, :, :) = grad(1:3, :, :, :) + trial_step*direction(1:3, :, :, :)
            IF (configuration == 5) THEN
               rho(1, 1, :) = iso_rho + trial_step*iso_drho
               tau(1, 1, :) = iso_tau + trial_step*iso_dtau
            END IF
            DO spin = 1, ns
               grad(4, 1, 1, spin) = NORM2(grad(1:3, 1, 1, spin))
            END DO
            CALL xc_rho_set_create(fields, bounds, rho_cutoff=section_get_rval(xc, 'DENSITY_CUTOFF'), &
                                 drho_cutoff=section_get_rval(xc, 'GRADIENT_CUTOFF'), tau_cutoff=section_get_rval(xc, 'TAU_CUTOFF'))
            CALL xc_rho_set_atom_update(fields, needs, ns, bounds)
            CALL fill_rho_set(fields, ns == 2, ns, needs, rho, grad, tau, 1, 1)
            CALL xc_dset_create(derivatives, local_bounds=bounds)
            vn = 0.0_dp
            vg = 0.0_dp
            vt = 0.0_dp
            IF (trial == 0) THEN
               IF (configuration == 4) THEN
                  CALL vxc_of_r_new(combination, fields, derivatives, 1, needs, weights, ns == 2, 1, 1, energy, vn, vg, vt)
                  center_gradient = vg(1, 1, 1, 1)
                  CALL xc_dset_release(derivatives)
                  CALL xc_dset_create(derivatives, local_bounds=bounds)
                  vn = 0.0_dp
                  vg = 0.0_dp
                  vt = 0.0_dp
               END IF
               CALL xc_2nd_deriv_of_r(fields, delta, xc, derivatives, weights, vn, vg, vt)
            ELSE
               CALL vxc_of_r_new(combination, fields, derivatives, 1, needs, weights, ns == 2, 1, 1, energy, vn, vg, vt)
               energies(trial) = energy
            END IF
            samples(1, :, trial + 1) = vn(1, 1, :)
            DO spin = 1, ns
               samples(2:4, spin, trial + 1) = vg(:, 1, 1, spin)
            END DO
            CALL xc_dset_release(derivatives)
            CALL xc_rho_set_release(fields)
         END DO
         error = MAX(error, MAXVAL(ABS((samples(:, :, 2) - samples(:, :, 3))/(2.0_dp*step) - samples(:, :, 1))))
         IF (configuration == 4) THEN
            error = MAX(error, ABS((energies(1) - energies(2))/(2.0_dp*step*gradient_scale) - center_gradient))
         END IF
         CALL xc_rho_set_release(delta)
         CALL section_vals_release(xc)
         CALL section_release(definition)
         DEALLOCATE (rho, grad, direction, original, tau, weights, samples, vn, vt, vg)
      END DO
      WRITE (*, '(A,ES15.6)') 'Cartesian XC kernel error:', error
      IF (error > 3.e-8_dp) ERROR STOP 'The Cartesian XC kernel is not the original potential derivative'
#if defined (__LIBXC)
      CALL check_low_density_tau_response()
#endif
   END SUBROUTINE check_cartesian_kernel

#if defined (__LIBXC)
! **************************************************************************************************
!> \brief Resolve the C2 tau response on physical one-orbital tangents near a minority density floor.
!>        Its large primitive Hessian must retain reciprocal contractions without a symmetry projection.
! **************************************************************************************************
   SUBROUTINE check_low_density_tau_response()
      REAL(dp) :: d_orbital_gradient(3, 2), dgrad(1, 3, 2, 2), dpsi(2), drho(1, 2, 2), &
         dtau(1, 2, 2), grad(1, 3, 2), orbital_gradient(3), pair(2), psi, rho(1, 2), tau(1, 2), &
         vg(1, 3, 2, 2), vg_sum(1, 3, 2), vn(1, 2, 2), vn_sum(1, 2), vt(1, 2, 2), vt_sum(1, 2)
      TYPE(section_type), POINTER                        :: definition
      TYPE(section_vals_type), POINTER                   :: xc

      INTEGER::i
      NULLIFY (definition, xc)
      CALL create_xc_section(definition); CALL section_vals_create(xc, definition)
      CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%MGGA_X_R2SCAN%_SECTION_PARAMETERS_', l_val=.TRUE.)
      CALL section_vals_val_set(xc, 'XC_FUNCTIONAL%MGGA_C_R2SCAN%_SECTION_PARAMETERS_', l_val=.TRUE.)
      rho(1, :) = [0.4_dp, 2.e-10_dp]; grad(1, :, 1) = [0.02_dp, 0.01_dp, -0.03_dp]; tau(1, 1) = 0.12_dp
      psi = SQRT(rho(1, 2)); orbital_gradient = [0.02_dp, -0.01_dp, 0.005_dp]
      grad(1, :, 2) = 2.0_dp*psi*orbital_gradient; tau(1, 2) = 0.5_dp*SUM(orbital_gradient**2)
      dpsi = [0.01_dp, -0.02_dp]
      d_orbital_gradient(:, 1) = [0.017_dp, -0.011_dp, 0.003_dp]
      d_orbital_gradient(:, 2) = [-0.013_dp, 0.019_dp, -0.007_dp]
      drho = 0.0_dp; dgrad = 0.0_dp; dtau = 0.0_dp
      DO i = 1, 2
         drho(1, 2, i) = 2.0_dp*psi*dpsi(i)
         dgrad(1, :, 2, i) = 2.0_dp*(dpsi(i)*orbital_gradient + psi*d_orbital_gradient(:, i))
         dtau(1, 2, i) = DOT_PRODUCT(orbital_gradient, d_orbital_gradient(:, i))
         CALL qs_upf_inverse_xc_field_kernel(xc, rho, grad, tau, drho(:, :, i), dgrad(:, :, :, i), dtau(:, :, i), &
                                             vn(:, :, i), vg(:, :, :, i), vt(:, :, i))
      END DO
      pair(1) = SUM(drho(:, :, 2)*vn(:, :, 1)) + SUM(dgrad(:, :, :, 2)*vg(:, :, :, 1)) + SUM(dtau(:, :, 2)*vt(:, :, 1))
      pair(2) = SUM(drho(:, :, 1)*vn(:, :, 2)) + SUM(dgrad(:, :, :, 1)*vg(:, :, :, 2)) + SUM(dtau(:, :, 1)*vt(:, :, 2))
      WRITE (*, '(A,ES15.6)') 'Low-density kinetic response reciprocity:', ABS(pair(1) - pair(2))
      IF (ABS(pair(1) - pair(2)) > 1.e-10_dp) ERROR STOP 'The low-density kinetic response is not reciprocal'
      CALL qs_upf_inverse_xc_field_kernel(xc, rho, grad, tau, SUM(drho, DIM=3), SUM(dgrad, DIM=4), SUM(dtau, DIM=3), &
                                          vn_sum, vg_sum, vt_sum)
      IF (MAXVAL(ABS(vn_sum - SUM(vn, DIM=3))) > 1.e-12_dp*MAX(1.0_dp, MAXVAL(ABS(vn_sum)))) THEN
         ERROR STOP 'The low-density kinetic response is not linear'
      END IF
      CALL section_vals_release(xc); CALL section_release(definition)
   END SUBROUTINE check_low_density_tau_response

! **************************************************************************************************
!> \brief Check meta-GGA potentials and kernels against independent differences of the projected energy.
! **************************************************************************************************
   SUBROUTINE check_libxc_tau_projection()
      CHARACTER(LEN=32), PARAMETER :: names(6) = [CHARACTER(LEN=32):: 'MGGA_X_TPSS', 'MGGA_C_TPSS',&
         'MGGA_X_R2SCAN', 'MGGA_C_R2SCAN', 'LDA_C_PW', 'GGA_C_PBE']
      REAL(dp), PARAMETER                                :: step = 1.e-5_dp

      INTEGER                                            :: axis, configuration, family, nconfig, &
                                                            nvar, spin_case
      LOGICAL                                            :: kinetic_boundary
      REAL(dp)                                           :: energy, first_error, minus, plus, &
                                                            second_error
      REAL(dp), ALLOCATABLE                              :: gm(:), gp(:), gradient(:), &
                                                            hessian(:, :), scratch(:, :), &
                                                            trial(:), x(:)
      TYPE(section_vals_type), POINTER                   :: combination
      TYPE(xc_rho_cflags_type)                           :: needs

      first_error = 0.0_dp
      second_error = 0.0_dp
      NULLIFY (combination)
      CALL section_vals_create(combination, specification)
      CALL section_vals_val_set(combination, 'MGGA_X_R2SCAN%_SECTION_PARAMETERS_', l_val=.TRUE.)
      DO spin_case = 1, 2
         needs = xc_functionals_get_needs(combination, spin_case == 2, kinetic_density_boundary=kinetic_boundary)
         IF (.NOT. (needs%tau .OR. needs%tau_spin) .OR. kinetic_boundary) THEN
            ERROR STOP 'Smooth Libxc kinetic projection introduced a sign-boundary constraint'
         END IF
         nvar = 3
         nconfig = 3
         IF (spin_case == 2) THEN
            nvar = 7
            nconfig = 6
         END IF
         ALLOCATE (x(nvar), trial(nvar), gradient(nvar), gp(nvar), gm(nvar), &
                   hessian(nvar, nvar), scratch(nvar, nvar))
         DO family = 1, SIZE(names)
            DO configuration = 1, nconfig
               IF (spin_case == 1) THEN
                  x(:) = [0.4_dp, 0.8_dp, 0.3_dp]
                  IF (configuration == 2) x(3) = 0.02_dp
                  IF (configuration == 3) x(3) = -0.02_dp
               ELSE
                  x(:) = [0.3_dp, 0.2_dp, 0.6_dp, 0.4_dp, 0.3_dp, 0.12_dp, 0.10_dp]
                  IF (configuration == 2) x(6:7) = [0.02_dp, 0.015_dp]
                  IF (configuration == 3) x(6) = -0.02_dp
                  IF (configuration == 4) x(6:7) = [-0.02_dp, -0.015_dp]
                  IF (configuration == 5) x(1) = -0.1_dp
                  IF (configuration == 6) x(2) = -0.1_dp
               END IF
               CALL evaluate_libxc_point(names(family), x, energy, gradient, hessian)
               IF (configuration >= 3) THEN
                  IF (INDEX(names(family), 'MGGA_X_') == 1 .AND. ABS(energy) < 1.e-4_dp) THEN
                     ERROR STOP 'Libxc discarded finite density at nonpositive tau'
                  END IF
                  trial(:) = x(:)
                  trial(nvar - spin_case + 1) = 1.e-10_dp
                  CALL evaluate_libxc_point(names(family), trial, plus, gp, scratch)
                  trial(nvar - spin_case + 1) = -1.e-10_dp
                  CALL evaluate_libxc_point(names(family), trial, minus, gm, scratch)
                  IF (ABS(plus - minus) > 1.e-9_dp) ERROR STOP 'Libxc energy is discontinuous through zero tau'
               END IF
               DO axis = 1, nvar
                  trial(:) = x(:)
                  trial(axis) = x(axis) + step
                  CALL evaluate_libxc_point(names(family), trial, plus, gp, scratch)
                  trial(axis) = x(axis) - step
                  CALL evaluate_libxc_point(names(family), trial, minus, gm, scratch)
                  first_error = MAX(first_error, &
                                    ABS((plus - minus)/(2.0_dp*step) - gradient(axis))/(1.0_dp + ABS(gradient(axis))))
                  second_error = MAX(second_error, &
                                     MAXVAL(ABS((gp - gm)/(2.0_dp*step) - hessian(:, axis))/ &
                                            (1.0_dp + ABS(hessian(:, axis)))))
               END DO
            END DO
         END DO
         DEALLOCATE (x, trial, gradient, gp, gm, hessian, scratch)
      END DO
      CALL section_vals_val_set(combination, 'TPSS%_SECTION_PARAMETERS_', l_val=.TRUE.)
      needs = xc_functionals_get_needs(combination, .FALSE., kinetic_density_boundary=kinetic_boundary)
      IF (.NOT. kinetic_boundary) ERROR STOP 'A projected component hid an active native kinetic input'
      CALL section_vals_val_set(combination, 'TPSS%_SECTION_PARAMETERS_', l_val=.FALSE.)
      needs = xc_functionals_get_needs(combination, .FALSE., kinetic_density_boundary=kinetic_boundary)
      IF (kinetic_boundary) ERROR STOP 'Inactive native kinetic component retained a sign boundary'
      CALL section_vals_release(combination)
      WRITE (*, '(A,2ES15.6)') 'Libxc projected-tau first/second derivative errors:', first_error, second_error
      IF (first_error > 3.e-8_dp) ERROR STOP 'Libxc projected-tau potential is not the energy derivative'
      IF (second_error > 2.e-6_dp) ERROR STOP 'Libxc projected-tau kernel is not the potential derivative'
   END SUBROUTINE check_libxc_tau_projection

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_libxc_c2_window()
      CHARACTER(LEN=32), PARAMETER :: names(4) = [CHARACTER(LEN=32):: 'MGGA_X_TPSS', 'MGGA_C_TPSS',&
         'MGGA_X_R2SCAN', 'MGGA_C_R2SCAN']
      REAL(dp), PARAMETER :: offsets(3) = [-0.6_dp, 0.2_dp, 0.6_dp], &
         relative_width = 64.0_dp*SQRT(EPSILON(0.0_dp))

      INTEGER                                            :: axis, configuration, family, nvar, &
                                                            spin_case
      REAL(dp)                                           :: em, emm, energy, ep, epp, first_error, &
                                                            first_fd, h, second_error, &
                                                            third_error, wa, wb, widtha, widthb
      REAL(dp), ALLOCATABLE :: gm(:), gmm(:), gp(:), gpp(:), gradient(:), hessian(:, :), hm(:, :), &
         hmm(:, :), hp(:, :), hpp(:, :), third(:, :, :), trial(:), x(:)

! Nonzero offsets keep the third-derivative differences well conditioned.

      first_error = 0.0_dp
      second_error = 0.0_dp
      third_error = 0.0_dp
      DO spin_case = 1, 2
         nvar = 3
         IF (spin_case == 2) nvar = 7
         ALLOCATE (x(nvar), trial(nvar), gradient(nvar), gm(nvar), gp(nvar), &
                   gmm(nvar), gpp(nvar), hessian(nvar, nvar), &
                   third(nvar, nvar, nvar), hm(nvar, nvar), hp(nvar, nvar), hmm(nvar, nvar), hpp(nvar, nvar))
         DO family = 1, SIZE(names)
            DO configuration = 1, SIZE(offsets)
               IF (spin_case == 1) THEN
                  x(:) = [0.4_dp, 0.64_dp, 0.3_dp]
                  wa = x(2)/(8.0_dp*x(1))
                  widtha = relative_width*wa
                  x(3) = wa + offsets(configuration)*widtha
               ELSE
                  x(:) = [0.3_dp, 0.2_dp, 0.055_dp, 0.16_dp, 0.09_dp, 0.12_dp, 0.10_dp]
                  wa = x(4)/(8.0_dp*x(1))
                  wb = x(5)/(8.0_dp*x(2))
                  widtha = relative_width*wa
                  widthb = relative_width*wb
                  x(6) = wa + offsets(configuration)*widtha
                  x(7) = wb - offsets(configuration)*widthb
               END IF
               ! The installed r2SCAN functions expose only first and second derivatives.
               IF (family <= 2) THEN
                  CALL evaluate_libxc_point(names(family), x, energy, gradient, hessian, third_all=third, contractions=.TRUE.)
               ELSE
                  CALL evaluate_libxc_point(names(family), x, energy, gradient, hessian, contractions=.TRUE.)
               END IF
               DO axis = 1, nvar
                  h = 0.01_dp*widtha
                  IF (spin_case == 1) THEN
                     IF (axis == 1) h = 0.01_dp*widtha/(wa/x(1))
                     IF (axis == 2) h = 0.01_dp*widtha/(wa/x(2))
                  ELSE
                     IF (axis == 1) h = 0.01_dp*widtha/(wa/x(1))
                     IF (axis == 2) h = 0.01_dp*widthb/(wb/x(2))
                     IF (axis == 3) h = 1.e-5_dp
                     IF (axis == 4) h = 0.01_dp*widtha/(wa/x(4))
                     IF (axis == 5) h = 0.01_dp*widthb/(wb/x(5))
                     IF (axis == 7) h = 0.01_dp*widthb
                  END IF
                  trial(:) = x(:); trial(axis) = x(axis) + h
                  CALL evaluate_libxc_point(names(family), trial, ep, gp, hp, contractions=.TRUE.)
                  trial(axis) = x(axis) - h
                  CALL evaluate_libxc_point(names(family), trial, em, gm, hm, contractions=.TRUE.)
                  trial(axis) = x(axis) + 2.0_dp*h
                  CALL evaluate_libxc_point(names(family), trial, epp, gpp, hpp, contractions=.TRUE.)
                  trial(axis) = x(axis) - 2.0_dp*h
                  CALL evaluate_libxc_point(names(family), trial, emm, gmm, hmm, contractions=.TRUE.)
                  first_fd = (8.0_dp*(ep - em) - (epp - emm))/(12.0_dp*h)
                  first_error = MAX(first_error, ABS(first_fd - gradient(axis))/(1.0_dp + ABS(gradient(axis))))
                  second_error = MAX(second_error, &
                      MAXVAL(ABS((8.0_dp*(gp - gm) - (gpp - gmm))/(12.0_dp*h) - hessian(:, axis))/(1.0_dp + ABS(hessian(:, axis)))))
                  IF (family <= 2) THEN
                     third_error = MAX(third_error, &
                                       MAXVAL(ABS((8.0_dp*(hp - hm) - (hpp - hmm))/(12.0_dp*h) - third(:, :, axis))/ &
                                              (1.0_dp + ABS(third(:, :, axis)))))
                  END IF
               END DO
            END DO
         END DO
         DEALLOCATE (x, trial, gradient, gm, gp, gmm, gpp, hessian, third, hm, hp, hmm, hpp)
      END DO
      WRITE (*, '(A,3ES15.6)') 'Libxc C2-window first/second/third derivative errors:', first_error, second_error, third_error
      IF (first_error > 2.e-6_dp) ERROR STOP 'C2-window energy Jacobian failed'
      IF (second_error > 2.e-5_dp) ERROR STOP 'C2-window potential Hessian failed'
      IF (third_error > 2.e-5_dp) ERROR STOP 'C2-window kernel third derivatives failed'
   END SUBROUTINE check_libxc_c2_window

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE check_libxc_c2_rounding()
      CHARACTER(LEN=32), PARAMETER :: names(4) = [CHARACTER(LEN=32):: 'MGGA_X_TPSS', 'MGGA_C_TPSS',&
         'MGGA_X_R2SCAN', 'MGGA_C_R2SCAN']
      REAL(dp), PARAMETER :: relative_width = 64.0_dp*SQRT(EPSILON(0.0_dp))

      INTEGER                                            :: channel, family, nvar, spin_case, &
                                                            tau_axis
      REAL(dp)                                           :: curve, energy, error, expected, slope, &
                                                            u, w(2), width(2)
      REAL(dp), ALLOCATABLE                              :: gp(:), gradient(:), hessian(:, :), &
                                                            hp(:, :), probe(:), x(:)

      error = 0.0_dp
      DO spin_case = 1, 2
         nvar = 3
         IF (spin_case == 2) nvar = 7
         ALLOCATE (x(nvar), probe(nvar), gradient(nvar), gp(nvar), hessian(nvar, nvar), hp(nvar, nvar))
         DO family = 1, SIZE(names)
            ! Exact binary transition locations keep rounding of the reference out of the curvature check.
            IF (spin_case == 1) THEN
               x(:) = [0.5_dp, 1.0_dp, 0.3_dp]
               w(1) = x(2)**2/(8.0_dp*x(1))
            ELSE
               x(:) = [0.5_dp, 0.25_dp, 0.5_dp, 0.5_dp, 0.25_dp, 0.125_dp, 0.0625_dp]
               w(1) = x(4)**2/(8.0_dp*x(1))
               w(2) = x(5)**2/(8.0_dp*x(2))
            END IF
            probe(:) = x(:)
            DO channel = 1, spin_case
               tau_axis = nvar - spin_case + channel
               width(channel) = relative_width*w(channel)
               x(tau_axis) = w(channel) + 0.99999_dp*width(channel)
               ! The nearby unprojected point supplies raw Libxc derivatives.
               probe(tau_axis) = w(channel) + 1.00001_dp*width(channel)
            END DO
            CALL evaluate_libxc_point(names(family), x, energy, gradient, hessian)
            CALL evaluate_libxc_point(names(family), probe, energy, gp, hp)
            DO channel = 1, spin_case
               tau_axis = nvar - spin_case + channel
               u = (x(tau_axis) - w(channel))/width(channel)
               slope = (1.0_dp + u)**2*(2.0_dp - u)/4.0_dp
               curve = 0.75_dp*(1.0_dp - u*u)/width(channel)
               expected = hp(tau_axis, tau_axis)*slope*slope + gp(tau_axis)*curve
               error = MAX(error, ABS(hessian(tau_axis, tau_axis) - expected)/(1.0_dp + ABS(expected)))
            END DO
         END DO
         DEALLOCATE (x, probe, gradient, gp, hessian, hp)
      END DO
      WRITE (*, '(A,ES15.6)') 'Libxc rounded-window curvature error:', error
      IF (error > 2.e-6_dp) ERROR STOP 'Rounded energy value discarded C2 projection curvature'
   END SUBROUTINE check_libxc_c2_rounding

! **************************************************************************************************
!> \brief Check the original-density energy normalization below Libxc's individual spin floors.
! **************************************************************************************************
   SUBROUTINE check_libxc_individual_floor()
      CHARACTER(LEN=24), PARAMETER :: names(6) = [CHARACTER(LEN=24) :: 'LDA_C_PW', 'GGA_C_PBE', &
         'MGGA_X_TPSS', 'MGGA_C_TPSS', 'MGGA_X_R2SCAN', 'MGGA_C_R2SCAN']

      INTEGER                                            :: axis, configuration, f
      REAL(dp) :: energy, error_first, error_second, error_third, gm(7), gp(7), gradient(7), &
         hessian(7, 7), hm(7, 7), hp(7, 7), minus, plus, step, third(2, 2, 2), trial(7), x(7)

      error_first = 0.0_dp
      error_second = 0.0_dp
      error_third = 0.0_dp
      DO f = 1, SIZE(names)
         DO configuration = 1, 6
            x = [0.6_dp, 0.01_dp, 0.21_dp, 0.2_dp, 0.02_dp, 0.3_dp, 0.2_dp]
            SELECT CASE (configuration)
            CASE (2)
               x(2) = -0.01_dp
            CASE (3)
               x(1:2) = 0.03_dp
            CASE (4)
               x(1:2) = [0.01_dp, 0.6_dp]
            CASE (5)
               x(7) = -0.02_dp ! Compose the density floor with the kinetic-density projection.
            CASE (6)
               x(1:2) = [-0.01_dp, 0.6_dp]
            END SELECT
            IF (f <= 2) THEN
               CALL evaluate_libxc_point(TRIM(names(f)), x, energy, gradient, hessian, 0.05_dp, third)
            ELSE
               CALL evaluate_libxc_point(TRIM(names(f)), x, energy, gradient, hessian, 0.05_dp)
            END IF
            DO axis = 1, SIZE(x)
               step = 1.e-6_dp
               trial = x
               trial(axis) = x(axis) + step
               CALL evaluate_libxc_point(TRIM(names(f)), trial, plus, gp, hp, 0.05_dp)
               trial(axis) = x(axis) - step
               CALL evaluate_libxc_point(TRIM(names(f)), trial, minus, gm, hm, 0.05_dp)
               error_first = MAX(error_first, ABS((plus - minus)/(2.0_dp*step) - gradient(axis)))
               error_second = MAX(error_second, MAXVAL(ABS((gp - gm)/(2.0_dp*step) - hessian(:, axis))))
               IF (f <= 2 .AND. axis <= 2) THEN
                  error_third = MAX(error_third, MAXVAL(ABS((hp(1:2, 1:2) - hm(1:2, 1:2))/ &
                                                            (2.0_dp*step) - third(:, :, axis))))
               END IF
            END DO
         END DO
      END DO
      WRITE (*, '(A,3ES15.6)') 'Libxc individual spin-floor first/second/third derivative errors:', &
         error_first, error_second, error_third
      IF (error_first > 2.e-7_dp) ERROR STOP 'Libxc individual spin-floor potential is not an energy derivative'
      IF (error_second > 2.e-6_dp) ERROR STOP 'Libxc individual spin-floor kernel is not a potential derivative'
      IF (error_third > 2.e-5_dp) ERROR STOP 'Libxc individual spin-floor third derivatives are inconsistent'
   END SUBROUTINE check_libxc_individual_floor

! **************************************************************************************************
!> \brief Compare both floor limits with independent one-sided energy differences.
! **************************************************************************************************
   SUBROUTINE check_libxc_floor_limits()
      CHARACTER(LEN=24), PARAMETER :: &
         names(3) = [CHARACTER(LEN=24) :: 'MGGA_X_R2SCAN', 'MGGA_C_R2SCAN', 'GGA_C_PBE']
      REAL(dp), PARAMETER                                :: cutoff = 0.05_dp, step = 1.e-6_dp, &
                                                            weight = 0.37_dp

      INTEGER                                            :: family, side
      LOGICAL                                            :: spin_density_floor
      REAL(dp)                                           :: energy, error, first, gradient(7), &
                                                            hessian(7, 7), limits(7, 2), selected, &
                                                            trial(7), values(2), x(7)
      TYPE(section_vals_type), POINTER                   :: combination
      TYPE(xc_rho_cflags_type)                           :: needs

      NULLIFY (combination)
      CALL section_vals_create(combination, specification)
      CALL section_vals_val_set(combination, 'PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      needs = xc_functionals_get_needs(combination, .TRUE., spin_density_floor=spin_density_floor)
      IF (spin_density_floor) ERROR STOP 'Native PBE incorrectly reports a Libxc spin floor'
      CALL check_spin_floor_targets(combination, .TRUE., [pbe_spin_density_floor])
      CALL section_vals_val_set(combination, 'GGA_C_PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      needs = xc_functionals_get_needs(combination, .TRUE., spin_density_floor=spin_density_floor)
      IF (.NOT. spin_density_floor) ERROR STOP 'Active Libxc component lost its spin floor'
      CALL check_spin_floor_targets(combination, .TRUE., [pbe_spin_density_floor, libxc_density_floor(cutoff)])
      needs = xc_functionals_get_needs(combination, .FALSE., spin_density_floor=spin_density_floor)
      IF (spin_density_floor) ERROR STOP 'Unpolarized Libxc incorrectly reports an individual-spin floor'
      CALL check_spin_floor_targets(combination, .FALSE., [REAL(dp)::])
      CALL section_vals_val_set(combination, 'GGA_C_PBE%SCALE', r_val=0.0_dp)
      needs = xc_functionals_get_needs(combination, .TRUE., spin_density_floor=spin_density_floor)
      IF (spin_density_floor) ERROR STOP 'Zero-scaled Libxc component reports an active floor'
      CALL check_spin_floor_targets(combination, .TRUE., [pbe_spin_density_floor])
      CALL section_vals_val_set(combination, 'GGA_C_PBE%SCALE', r_val=1.0_dp)
      CALL section_vals_val_set(combination, 'GGA_C_PBE%_SECTION_PARAMETERS_', l_val=.FALSE.)
      needs = xc_functionals_get_needs(combination, .TRUE., spin_density_floor=spin_density_floor)
      IF (spin_density_floor) ERROR STOP 'Inactive Libxc component reports an active floor'
      CALL check_spin_floor_targets(combination, .TRUE., [pbe_spin_density_floor])
      CALL section_vals_val_set(combination, 'GGA_C_PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      CALL section_vals_val_set(combination, 'PBE%_SECTION_PARAMETERS_', l_val=.FALSE.)
      CALL check_spin_floor_targets(combination, .TRUE., [libxc_density_floor(cutoff)])
      CALL section_vals_release(combination)
      error = 0.0_dp
      x = [0.4_dp, libxc_density_floor(cutoff), 0.7_dp, 0.6_dp, 0.2_dp, 0.3_dp, -0.02_dp]
      DO family = 1, SIZE(names)
         CALL evaluate_libxc_point(TRIM(names(family)), x, energy, gradient, hessian, cutoff)
         DO side = 1, 2
            CALL evaluate_libxc_point(TRIM(names(family)), x, selected, limits(:, side), hessian, cutoff, &
                                      floor_slopes=[-1.0_dp, REAL(side - 1, dp)])
            IF (ABS(selected - energy) > 1.e-14_dp) ERROR STOP 'A floor derivative selection changed the energy'
            trial = x
            trial(2) = x(2) + REAL(2*side - 3, dp)*step
            CALL evaluate_libxc_point(TRIM(names(family)), trial, values(1), gradient, hessian, cutoff)
            trial(2) = x(2) + REAL(2*side - 3, dp)*step*0.5_dp
            CALL evaluate_libxc_point(TRIM(names(family)), trial, values(2), gradient, hessian, cutoff)
            first = REAL(2*side - 3, dp)*(4.0_dp*values(2) - values(1) - 3.0_dp*energy)/step
            error = MAX(error, ABS(first - limits(2, side)))
            IF (ABS(first - limits(2, side)) > 1.e-7_dp) THEN
               WRITE (*, '(A,A,I3,3ES22.13)') 'Libxc floor limit ', TRIM(names(family)), side, &
                  first, limits(2, side), ABS(first - limits(2, side))
            END IF
         END DO
         CALL evaluate_libxc_point(TRIM(names(family)), x, selected, gradient, hessian, cutoff, &
                                   floor_slopes=[-1.0_dp, weight])
         IF (MAXVAL(ABS(gradient - ((1.0_dp - weight)*limits(:, 1) + weight*limits(:, 2)))) > 1.e-12_dp) THEN
            ERROR STOP 'Spin and kinetic density floors used different limiting weights'
         END IF
      END DO
      IF (error > 1.e-7_dp) ERROR STOP 'A selected spin-floor limit is not a one-sided energy derivative'
   END SUBROUTINE check_libxc_floor_limits

! **************************************************************************************************
!> \brief Check correlation potentials where a small spin power multiplies a large reduced tau.
! **************************************************************************************************
   SUBROUTINE check_libxc_spin_powers()
      CHARACTER(LEN=24), PARAMETER :: &
         names(2) = [CHARACTER(LEN=24) :: 'MGGA_C_TPSS', 'MGGA_C_R2SCAN']
      REAL(dp), PARAMETER :: &
         x(7) = [0.003_dp, -1.e-9_dp, 0.004_dp, 0.0040003_dp, 4.7e-7_dp, 0.000786_dp, 0.000112_dp]

      INTEGER                                            :: family, order
      REAL(dp)                                           :: energy, error, estimates(2), &
                                                            gradient(7), hessian(7, 7), minus, &
                                                            plus, scratch(7, 7), step, trial(7), &
                                                            values(7)

      error = 0.0_dp
      DO family = 1, SIZE(names)
         CALL evaluate_libxc_point(TRIM(names(family)), x, energy, gradient, hessian, 1.e-10_dp)
         DO order = 1, 2
            step = x(1)*1.e-3_dp/REAL(order, dp)
            trial = x
            trial(1) = x(1) + step
            CALL evaluate_libxc_point(TRIM(names(family)), trial, plus, values, scratch, 1.e-10_dp)
            trial(1) = x(1) - step
            CALL evaluate_libxc_point(TRIM(names(family)), trial, minus, values, scratch, 1.e-10_dp)
            estimates(order) = (plus - minus)/(2.0_dp*step)
         END DO
         error = MAX(error, ABS((4.0_dp*estimates(2) - estimates(1))/3.0_dp - gradient(1)))
      END DO
      WRITE (*, '(A,ES15.6)') 'Libxc small-spin-power potential error:', error
      IF (error > 2.e-7_dp) ERROR STOP 'Libxc small-spin-power potential is not an energy derivative'
   END SUBROUTINE check_libxc_spin_powers

! **************************************************************************************************
!> \brief Evaluate Libxc with independently varied density, gradient-norm and kinetic-density inputs.
!> \param name Functional name.
!> \param x Three restricted variables or seven spin variables.
!> \param energy Energy density.
!> \param gradient First derivatives with a preceding functional contribution removed.
!> \param hessian Second derivatives in the same independent variables.
!> \param density_cutoff Optional cutoff for the individual-spin-floor oracle.
!> \param third_rho Optional third derivatives in the two spin densities.
!> \param third_all Optional third derivatives in every independent variable.
!> \param contractions Use Libxc gradient contractions instead of CP2K gradient norms.
!> \param floor_slopes Optional first-derivative weights at an exact spin-density floor.
! **************************************************************************************************
   SUBROUTINE evaluate_libxc_point(name, x, energy, gradient, hessian, density_cutoff, third_rho, third_all, contractions, &
                                   floor_slopes)
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      REAL(dp), INTENT(IN)                               :: x(:)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(SIZE(x)), &
                                                            hessian(SIZE(x), SIZE(x))
      REAL(dp), INTENT(IN), OPTIONAL                     :: density_cutoff
      REAL(dp), INTENT(OUT), OPTIONAL :: third_rho(2, 2, 2), third_all(SIZE(x), SIZE(x), SIZE(x))
      LOGICAL, INTENT(IN), OPTIONAL                      :: contractions
      REAL(dp), INTENT(IN), OPTIONAL                     :: floor_slopes(2)

      INTEGER                                            :: bounds(2, 3), i, j, k, labels(7), &
                                                            nspins, order
      LOGICAL                                            :: use_contractions
      REAL(dp)                                           :: cutoff
      REAL(dp), POINTER                                  :: values(:, :, :)
      TYPE(section_vals_type), POINTER                   :: parameters
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_derivative_type), POINTER                  :: derivative
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      bounds = 1
      use_contractions = .FALSE.
      IF (PRESENT(contractions)) use_contractions = contractions
      labels = 0
      needs%norm_drho = .TRUE.
      IF (SIZE(x) == 3) THEN
         nspins = 1
         labels(1:3) = [deriv_rho, deriv_norm_drho, deriv_tau]
         needs%rho = .TRUE.
         needs%tau = .TRUE.
         needs%laplace_rho = .TRUE.
      ELSE
         nspins = 2
         labels = [deriv_rhoa, deriv_rhob, deriv_norm_drho, deriv_norm_drhoa, deriv_norm_drhob, deriv_tau_a, deriv_tau_b]
         needs%rho_spin = .TRUE.
         needs%norm_drho_spin = .TRUE.
         needs%tau_spin = .TRUE.
         needs%laplace_rho_spin = .TRUE.
      END IF
      IF (use_contractions) THEN
         IF (nspins == 1) THEN
            labels(2) = deriv_gamma
         ELSE
            labels(3:5) = [deriv_gamma_ab, deriv_gamma_aa, deriv_gamma_bb]
         END IF
      END IF
      cutoff = 1.e-20_dp
      IF (PRESENT(density_cutoff)) cutoff = density_cutoff
      CALL xc_rho_set_create(rho_set, bounds, rho_cutoff=cutoff, tau_cutoff=1.e-20_dp)
      CALL xc_rho_set_atom_update(rho_set, needs, nspins, bounds)
      IF (nspins == 1) THEN
         rho_set%rho = x(1)
         rho_set%norm_drho = x(2)
         rho_set%tau = x(3)
         rho_set%laplace_rho = 0.0_dp
         IF (use_contractions) rho_set%norm_drho = SQRT(x(2))
      ELSE
         rho_set%rhoa = x(1)
         rho_set%rhob = x(2)
         rho_set%norm_drho = x(3)
         rho_set%norm_drhoa = x(4)
         rho_set%norm_drhob = x(5)
         rho_set%tau_a = x(6)
         rho_set%tau_b = x(7)
         rho_set%laplace_rhoa = 0.0_dp
         rho_set%laplace_rhob = 0.0_dp
         IF (use_contractions) THEN
            rho_set%norm_drho = SQRT(2.0_dp*x(3) + x(4) + x(5))
            rho_set%norm_drhoa = SQRT(x(4))
            rho_set%norm_drhob = SQRT(x(5))
         END IF
      END IF
      rho_set%has = needs
      IF (PRESENT(floor_slopes)) THEN
         IF (nspins /= 2 .OR. PRESENT(third_rho) .OR. PRESENT(third_all)) ERROR STOP 'Invalid first-order floor control'
         ALLOCATE (rho_set%spin_floor_slopes(2, 1))
         rho_set%spin_floor_slopes(:, 1) = floor_slopes
      END IF
      CALL xc_dset_create(derivatives, local_bounds=bounds)
      DO i = 1, SIZE(x)
         derivative => xc_dset_get_derivative(derivatives, [labels(i)], allocate_deriv=.TRUE.)
         CALL xc_derivative_get(derivative, deriv_data=values)
         values = 0.125_dp
         DO j = i, SIZE(x)
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)], allocate_deriv=.TRUE.)
            CALL xc_derivative_get(derivative, deriv_data=values)
            values = 0.125_dp
         END DO
      END DO
      order = 2
      IF (PRESENT(floor_slopes)) order = 1
      IF (PRESENT(third_rho) .OR. PRESENT(third_all)) THEN
         IF (PRESENT(third_rho) .AND. nspins /= 2) ERROR STOP 'Spin third-derivative oracle requires two spins'
         order = 3
         DO i = 1, SIZE(x)
            DO j = 1, SIZE(x)
               DO k = 1, SIZE(x)
                  derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j), labels(k)], allocate_deriv=.TRUE.)
                  CALL xc_derivative_get(derivative, deriv_data=values)
                  values = 0.125_dp
               END DO
            END DO
         END DO
      END IF
      NULLIFY (parameters)
      IF (nspins == 1) THEN
         CALL libxc_spin_unpolarized_eval(rho_set, derivatives, order, parameters, func_name_override=name)
      ELSE
         CALL libxc_spin_polarized_eval(rho_set, derivatives, order, parameters, func_name_override=name)
      END IF
      derivative => xc_dset_get_derivative(derivatives, [INTEGER::])
      CALL xc_derivative_get(derivative, deriv_data=values)
      energy = values(1, 1, 1)
      DO i = 1, SIZE(x)
         derivative => xc_dset_get_derivative(derivatives, [labels(i)])
         CALL xc_derivative_get(derivative, deriv_data=values)
         gradient(i) = values(1, 1, 1) - 0.125_dp
         DO j = i, SIZE(x)
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)])
            CALL xc_derivative_get(derivative, deriv_data=values)
            hessian(i, j) = values(1, 1, 1) - 0.125_dp
            hessian(j, i) = hessian(i, j)
         END DO
      END DO
      IF (PRESENT(third_rho)) THEN
         DO i = 1, 2
            DO j = 1, 2
               DO k = 1, 2
                  derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j), labels(k)])
                  CALL xc_derivative_get(derivative, deriv_data=values)
                  third_rho(i, j, k) = values(1, 1, 1) - 0.125_dp
               END DO
            END DO
         END DO
      END IF
      IF (PRESENT(third_all)) THEN
         DO k = 1, SIZE(x)
            DO j = 1, SIZE(x)
               DO i = 1, SIZE(x)
                  derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j), labels(k)])
                  CALL xc_derivative_get(derivative, deriv_data=values)
                  third_all(i, j, k) = values(1, 1, 1) - 0.125_dp
               END DO
            END DO
         END DO
         IF (.NOT. ALL(ieee_is_finite(third_all))) ERROR STOP 'Nonfinite Libxc third derivatives'
      END IF
      IF (.NOT. ieee_is_finite(energy) .OR. .NOT. ALL(ieee_is_finite(gradient)) .OR. &
          .NOT. ALL(ieee_is_finite(hessian))) ERROR STOP 'Nonfinite Libxc projected-tau result'
      CALL xc_dset_release(derivatives)
      CALL xc_rho_set_release(rho_set)
   END SUBROUTINE evaluate_libxc_point
#endif

! **************************************************************************************************
!> \brief Check that actual physical floor values retain all active components exactly once.
!> \param combination Actual functional combination.
!> \param lsd Whether the physical density is spin polarized.
!> \param expected Distinct expected physical target values.
! **************************************************************************************************
   SUBROUTINE check_spin_floor_targets(combination, lsd, expected)
      TYPE(section_vals_type), POINTER                   :: combination
      LOGICAL, INTENT(IN)                                :: lsd
      REAL(dp), INTENT(IN)                               :: expected(:)

      INTEGER                                            :: i
      REAL(dp), ALLOCATABLE                              :: actual(:)

      ALLOCATE (actual, SOURCE=xc_functionals_spin_floors(combination, lsd, 0.05_dp))
      IF (SIZE(actual) /= SIZE(expected)) ERROR STOP 'Wrong number of component-dependent spin-density floors'
      DO i = 1, SIZE(expected)
         IF (COUNT(actual == expected(i)) /= 1) ERROR STOP 'Lost or duplicated an actual physical spin-density floor'
      END DO
   END SUBROUTINE check_spin_floor_targets

! **************************************************************************************************
!> \brief Check one-sided native PBE energy derivatives without moving its original density floor.
! **************************************************************************************************
   SUBROUTINE check_pbe_floor_limits()
      REAL(dp), PARAMETER                                :: level = pbe_spin_density_floor, &
                                                            step = level*1.e-3_dp, weight = 0.37_dp

      INTEGER                                            :: side, spin, variant
      LOGICAL                                            :: active
      REAL(dp) :: delta, energy, error, first, gradient(5), hessian(5, 5), limits(5, 2), &
         scratch(5, 5), selected, slopes(2), trial(5), values(2), x(5)
      TYPE(xc_rho_cflags_type)                           :: needs

      needs = xc_functionals_get_needs(functional, .TRUE., pbe_density_floor=active)
      IF (.NOT. active) ERROR STOP 'Native PBE lost its physical spin floor'
      CALL check_spin_floor_targets(functional, .TRUE., [pbe_spin_density_floor])
      needs = xc_functionals_get_needs(functional, .FALSE., pbe_density_floor=active)
      IF (active) ERROR STOP 'Unpolarized PBE reports an individual-spin floor'
      CALL check_spin_floor_targets(functional, .FALSE., [REAL(dp)::])
      CALL section_vals_val_set(functional, 'PBE%SCALE_X', r_val=0.0_dp)
      CALL section_vals_val_set(functional, 'PBE%SCALE_C', r_val=0.0_dp)
      needs = xc_functionals_get_needs(functional, .TRUE., pbe_density_floor=active)
      IF (active) ERROR STOP 'Zero-scaled PBE reports an active spin floor'
      CALL check_spin_floor_targets(functional, .TRUE., [REAL(dp)::])
      CALL section_vals_val_set(functional, 'PBE%SCALE_X', r_val=1.0_dp)
      CALL section_vals_val_set(functional, 'PBE%SCALE_C', r_val=1.0_dp)
      error = 0.0_dp
      DO variant = 1, SIZE(variants)
         CALL section_vals_val_set(functional, 'PBE%PARAMETRIZATION', i_val=variants(variant))
         DO spin = 1, 2
            x(1:2) = 2.0_dp*level
            x(spin) = level
            x(3:5) = [0.7_dp, 0.4_dp, 0.3_dp]*level**(4.0_dp/3.0_dp)
            CALL evaluate(x, energy, gradient, hessian, derivative_order=1)
            DO side = 1, 2
               slopes = -1.0_dp
               slopes(spin) = REAL(side - 1, dp)
               CALL evaluate(x, selected, limits(:, side), hessian, derivative_order=1, floor_slopes=slopes)
               IF (selected /= energy) ERROR STOP 'A native PBE floor selection changed the energy'
               trial = x
               trial(spin) = x(spin) + REAL(2*side - 3, dp)*step
               CALL evaluate(trial, values(1), gradient, hessian, derivative_order=1)
               trial(spin) = x(spin) + REAL(2*side - 3, dp)*step*0.5_dp
               CALL evaluate(trial, values(2), gradient, hessian, derivative_order=1)
               first = REAL(2*side - 3, dp)*(4.0_dp*values(2) - values(1) - 3.0_dp*energy)/step
               error = MAX(error, ABS(first - limits(spin, side)))
            END DO
            slopes(spin) = weight
            CALL evaluate(x, selected, gradient, hessian, derivative_order=1, floor_slopes=slopes)
            IF (MAXVAL(ABS(gradient - ((1.0_dp - weight)*limits(:, 1) + weight*limits(:, 2)))) > 1.e-12_dp) THEN
               ERROR STOP 'Native PBE did not preserve accumulated contributions and independent gradient derivatives'
            END IF
         END DO
      END DO
      WRITE (*, '(A,ES15.6)') 'Native PBE selected spin-floor energy derivative error:', error
      IF (error > 2.e-8_dp) ERROR STOP 'A native PBE floor limit is not a one-sided energy derivative'

      ! PBEsol exchange at a symmetry point with a negative Fourier spin density.
      CALL section_vals_val_set(functional, 'PBE%SCALE_C', r_val=0.0_dp)
      x = [-1.e-3_dp, 4.e-4_dp, 1.6e-16_dp, 8.e-17_dp, 8.e-17_dp]
      CALL evaluate(x, energy, gradient, hessian)
      IF (gradient(4) /= 0.0_dp .OR. ANY(hessian(:, 4) /= 0.0_dp)) THEN
         ERROR STOP 'PBEsol exchange amplifies gradient noise at a negative spin density'
      END IF

      x(1:2) = [-0.37_dp, 2.0_dp]*level
      x(3:5) = [0.7_dp, 0.4_dp, 0.3_dp]*level**(4.0_dp/3.0_dp)
      CALL evaluate(x, energy, gradient, hessian)
      DO side = 1, 4, 3
         delta = 1.e-4_dp*ABS(x(side))
         trial = x
         trial(side) = x(side) - delta
         CALL evaluate(trial, values(1), limits(:, 1), scratch)
         trial(side) = x(side) + delta
         CALL evaluate(trial, values(2), limits(:, 2), scratch)
         first = (values(2) - values(1))/(2.0_dp*delta)
         IF (ABS(first - gradient(side)) > 2.e-7_dp) ERROR STOP 'Incorrect PBEsol exchange derivative in the taper'
         IF (ANY(ABS((limits(:, 2) - limits(:, 1))/(2.0_dp*delta) - hessian(:, side)) > &
                 1.e-5_dp*MAX(1.0_dp, ABS(hessian(:, side))))) ERROR STOP 'Incorrect PBEsol exchange kernel in the taper'
      END DO
      CALL section_vals_val_set(functional, 'PBE%SCALE_C', r_val=1.0_dp)
   END SUBROUTINE check_pbe_floor_limits

! **************************************************************************************************
!> \brief Check component-specific floor routing, physical keys and clearing between atomic batches.
! **************************************************************************************************
   SUBROUTINE check_xc_floor_selection()
      INTEGER                                            :: bounds(2, 3), c, domain, families, &
                                                            family, generation, keys(3, 4), &
                                                            point(3, 1), points(3, 4), &
                                                            spin_labels(4)
      INTEGER, ALLOCATABLE                               :: owners(:), selected_rows(:)
      REAL(dp) :: data_gradient(4, 4, 1, 2), data_rho(4, 1, 2), data_tau(4, 1, 2), delta(4), &
         hmat(3, 3), level, quadrature(4, 1, 1), reference
      REAL(dp), ALLOCATABLE                              :: jumps(:)
      TYPE(section_vals_type), POINTER                   :: combination
      TYPE(skala_density_constraints_type)               :: constraints
      TYPE(xc_derivative_set_type)                       :: negative, positive
      TYPE(xc_derivative_type), POINTER                  :: first, second
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: fields

      NULLIFY (combination)
      CALL section_vals_create(combination, specification)
      CALL section_vals_val_set(combination, 'PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      families = 1
#if defined(__LIBXC)
      CALL section_vals_val_set(combination, 'GGA_C_PBE%_SECTION_PARAMETERS_', l_val=.TRUE.)
      families = 2
#endif
      generation = skala_density_samples_generation(constraints)
      CALL skala_density_samples_begin(constraints)
      IF (generation == skala_density_samples_generation(constraints)) ERROR STOP 'New samples reused a generation'
      generation = skala_density_samples_generation(constraints)
      CALL skala_density_samples_end(constraints)
      CALL skala_density_constraints_clear_selection(constraints)
      IF (generation /= skala_density_samples_generation(constraints)) ERROR STOP 'Derivative selection changed sample generation'
      CALL skala_density_constraints_reset(constraints)
      IF (generation == skala_density_samples_generation(constraints)) ERROR STOP 'Cleared samples retained a generation'
      bounds(:, 1) = [-1, 0]
      bounds(:, 2) = [2, 3]
      bounds(:, 3) = [4, 4]
      hmat = 0.0_dp
      hmat(1, 1) = 1.0_dp
      hmat(2, 2) = 1.0_dp
      hmat(3, 3) = 1.0_dp
      needs%rho_spin = .TRUE.
      CALL xc_rho_set_create(fields, bounds, rho_cutoff=0.05_dp)
      CALL xc_rho_set_atom_update(fields, needs, 2, bounds)
      fields%rhoa = 0.4_dp
      fields%rhob = 0.3_dp
      DO family = 1, families
         level = pbe_spin_density_floor
#if defined(__LIBXC)
         IF (family == 2) level = libxc_density_floor(fields%rho_cutoff)
#endif
         DO domain = skala_fft_domain, skala_last_sample_domain
            fields%rhob(0, 2, 4) = level
            point(:, 1) = [2, 4, 1]
            IF (domain == skala_fft_domain) point(:, 1) = [0, 2, 4]
            IF (domain > 2) point(:, 1) = [2, 4, 2]
            keys = 0
            keys(:, 2) = point(:, 1)
            CALL skala_density_constraints_set(constraints, point, [2], [0.37_dp], 1.e-14_dp, 1.e-20_dp, &
                                               2, [2, 2, 1], bounds, hmat, RESHAPE([REAL(dp)::0, 0, 0, 1, 0, 0], [3, 2]), &
                                               domains=[domain], atomic_sizes=[0, 6], targets=[level], &
                                               paw_sizes=RESHAPE([0, 0, 6, 3], [2, 2]))
            IF (domain == skala_fft_domain) THEN
               CALL xc_functionals_select_floor_limits(combination, constraints, fields, 2, domain, &
                                                       selected_rows=selected_rows)
            ELSE
               CALL xc_functionals_select_floor_limits(combination, constraints, fields, 2, domain, keys, &
                                                       selected_rows=selected_rows)
            END IF
            IF (ANY(selected_rows /= [2])) ERROR STOP 'Wrong owned spin-floor row'
            IF (family == 1) THEN
               IF (.NOT. ALLOCATED(fields%pbe_spin_floor_slopes)) ERROR STOP 'Missing native PBE floor derivative'
               IF (ALLOCATED(fields%spin_floor_slopes)) ERROR STOP 'PBE floor selected a Libxc derivative'
               IF (ABS(fields%pbe_spin_floor_slopes(2, 2) - 0.63_dp) > 1.e-15_dp) ERROR STOP 'Wrong PBE floor row'
               fields%pbe_spin_floor_slopes(2, 2) = -1.0_dp
               IF (ANY(fields%pbe_spin_floor_slopes /= -1.0_dp)) ERROR STOP 'PBE selected an unrelated sample'
            ELSE
               IF (.NOT. ALLOCATED(fields%spin_floor_slopes)) ERROR STOP 'Missing Libxc floor derivative'
               IF (ALLOCATED(fields%pbe_spin_floor_slopes)) ERROR STOP 'Libxc floor selected a PBE derivative'
               IF (ABS(fields%spin_floor_slopes(2, 2) - 0.63_dp) > 1.e-15_dp) ERROR STOP 'Wrong Libxc floor row'
               fields%spin_floor_slopes(2, 2) = -1.0_dp
               IF (ANY(fields%spin_floor_slopes /= -1.0_dp)) ERROR STOP 'Libxc selected an unrelated sample'
            END IF
            fields%rhob(0, 2, 4) = 2.0_dp*level
            CALL xc_functionals_select_floor_limits(combination, constraints, fields, 2, domain, keys, &
                                                    selected_rows=selected_rows)
            IF (ANY(selected_rows /= 0)) ERROR STOP 'An off-surface floor kept its owned row'
            IF (ALLOCATED(fields%spin_floor_slopes) .OR. ALLOCATED(fields%pbe_spin_floor_slopes)) THEN
               ERROR STOP 'A stale floor derivative survived an off-surface batch'
            END IF
            CALL skala_density_constraints_reset(constraints)
         END DO
      END DO
      CALL xc_rho_set_release(fields)
      ! Compare a batched jump with independent one-slope evaluations. Two spins share
      ! one point, another point is distinct, and an unowned zero target must not disable them.
      bounds(1, :) = 1
      bounds(2, :) = [4, 1, 1]
      needs = xc_functionals_get_needs(combination, .TRUE., calc_potential=.TRUE.)
      CALL xc_rho_set_create(fields, bounds, rho_cutoff=1.e-14_dp)
      CALL xc_rho_set_atom_update(fields, needs, 2, bounds)
      IF (.NOT. xc_functionals_floor_jumps_available(combination)) ERROR STOP 'Missing local floor-jump provider'
      keys(:, 1) = [2, 4, 1]
      keys(:, 2) = [1, 3, 1]
      keys(:, 3) = [2, 5, 1]
      keys(:, 4) = [1, 4, 1]
      points(:, 1) = keys(:, 1)
      points(:, 2) = keys(:, 1)
      points(:, 3) = keys(:, 3)
      points(:, 4) = [2, 6, 1]
      spin_labels = [1, 2, 2, 1]
      quadrature(:, 1, 1) = [0.17_dp, 0.23_dp, 0.41_dp, 0.19_dp]
      data_gradient = 0.0_dp
      data_tau = 0.0_dp
      DO family = 1, families
         level = pbe_spin_density_floor
#if defined(__LIBXC)
         IF (family == 2) level = libxc_density_floor(fields%rho_cutoff)
#endif
         data_rho = 0.3_dp
         data_rho(1, 1, :) = level
         data_rho(3, 1, 2) = level
         CALL fill_rho_set(fields, .TRUE., 2, needs, data_rho, data_gradient, data_tau, 4, 1)
         CALL skala_density_constraints_set(constraints, points, spin_labels, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
                                            1.e-14_dp, 1.e-20_dp, 2, [4, 1, 1], bounds, hmat, &
                                            RESHAPE([REAL(dp)::0, 0, 0, 1, 0, 0], [3, 2]), &
                                            domains=SPREAD(skala_background_domain, 1, 4), &
                                            atomic_sizes=[0, 6], targets=[level, level, level, 0.0_dp])
         CALL xc_functionals_select_floor_limits(combination, constraints, fields, 2, skala_background_domain, &
                                                 keys, selected_rows=selected_rows)
         IF (ANY(selected_rows /= [1, 1, 3, 0])) ERROR STOP 'Coupled floor rows changed'
         CALL xc_dset_create(positive, local_bounds=bounds)
         CALL xc_functionals_eval(combination, .TRUE., fields, positive, 1)
         CALL skala_density_jumps_begin(constraints)
         CALL xc_functionals_collect_floor_jumps(combination, constraints, fields, positive, selected_rows, &
                                                 skala_background_domain, -1.0_dp, quadrature)
         CALL skala_density_jumps_finish(constraints, jumps, owners)
         IF (ANY(owners /= [1, 1, 1, 0])) ERROR STOP 'Local floor-jump ownership changed'
         IF (jumps(4) /= 0.0_dp) ERROR STOP 'An unowned floor supplied a jump'
         IF (MAXVAL(ABS(jumps(:3))) <= 1.e-18_dp) ERROR STOP 'The floor-jump comparison has no resolved change'
         DO c = 1, 3
            CALL xc_functionals_select_floor_limits(combination, constraints, fields, 2, skala_background_domain, keys)
            IF (family == 1) THEN
               fields%pbe_spin_floor_slopes(spin_labels(c), selected_rows(c)) = 0.0_dp
            ELSE
               fields%spin_floor_slopes(spin_labels(c), selected_rows(c)) = 0.0_dp
            END IF
            CALL xc_dset_create(negative, local_bounds=bounds)
            CALL xc_functionals_eval(combination, .TRUE., fields, negative, 1)
            first => xc_dset_get_derivative(positive, [MERGE(deriv_rhoa, deriv_rhob, spin_labels(c) == 1)])
            second => xc_dset_get_derivative(negative, [MERGE(deriv_rhoa, deriv_rhob, spin_labels(c) == 1)])
            delta = RESHAPE(second%deriv_data - first%deriv_data, [4])
            reference = -quadrature(selected_rows(c), 1, 1)*delta(selected_rows(c))
            IF (ABS(jumps(c) - reference) > 64.0_dp*EPSILON(0.0_dp)*MAX(1.0_dp, ABS(reference))) THEN
               ERROR STOP 'Batched floor jump differs from an independent single-slope evaluation'
            END IF
            CALL xc_dset_release(negative)
         END DO
         CALL xc_dset_release(positive)
         CALL skala_density_constraints_reset(constraints)
      END DO
      CALL xc_rho_set_release(fields)
      CALL section_vals_release(combination)
   END SUBROUTINE check_xc_floor_selection

! **************************************************************************************************
!> \brief Evaluate native PBE in its independent spin-density and gradient-norm variables.
!> \param x Two spin densities followed by total, alpha and beta gradient norms.
!> \param energy Energy density.
!> \param gradient First derivatives, with the accumulation of another functional preserved.
!> \param hessian Second derivatives in the same independent variables.
!> \param derivative_order ...
!> \param floor_slopes Optional first-derivative weights at the native PBE spin floor.
! **************************************************************************************************
   SUBROUTINE evaluate(x, energy, gradient, hessian, derivative_order, floor_slopes)
      REAL(dp), INTENT(IN)                               :: x(5)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(5), hessian(5, 5)
      INTEGER, INTENT(IN), OPTIONAL                      :: derivative_order
      REAL(dp), INTENT(IN), OPTIONAL                     :: floor_slopes(2)

      INTEGER                                            :: bounds(2, 3), i, j, order
      REAL(dp), POINTER                                  :: values(:, :, :)
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_derivative_type), POINTER                  :: derivative
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      order = 2
      IF (PRESENT(derivative_order)) order = derivative_order
      bounds = 1
      needs = xc_functionals_get_needs(functional, lsd=.TRUE., calc_potential=.TRUE.)
      needs%norm_drho = .TRUE.
      CALL xc_rho_set_create(rho_set, bounds, rho_cutoff=1.e-20_dp)
      CALL xc_rho_set_atom_update(rho_set, needs, 2, bounds)
      rho_set%rhoa = x(1)
      rho_set%rhob = x(2)
      rho_set%norm_drho = x(3)
      rho_set%norm_drhoa = x(4)
      rho_set%norm_drhob = x(5)
      rho_set%has%rho_spin = .TRUE.
      rho_set%has%norm_drho = .TRUE.
      rho_set%has%norm_drho_spin = .TRUE.
      IF (PRESENT(floor_slopes)) THEN
         ALLOCATE (rho_set%pbe_spin_floor_slopes(2, 1))
         rho_set%pbe_spin_floor_slopes(:, 1) = floor_slopes
         rho_set%spin_floor_tolerance = 1.e-20_dp
      END IF
      CALL xc_dset_create(derivatives, local_bounds=bounds)
      ! Seed every first/second derivative to catch overwriting earlier functional contributions.
      DO i = 1, 5
         derivative => xc_dset_get_derivative(derivatives, [labels(i)], allocate_deriv=.TRUE.)
         CALL xc_derivative_get(derivative, deriv_data=values)
         values = 0.125_dp
         DO j = i, 5
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)], allocate_deriv=.TRUE.)
            CALL xc_derivative_get(derivative, deriv_data=values)
            values = 0.125_dp
         END DO
      END DO
      CALL xc_functionals_eval(functional, lsd=.TRUE., rho_set=rho_set, deriv_set=derivatives, deriv_order=order)
      derivative => xc_dset_get_derivative(derivatives, [INTEGER::])
      CALL xc_derivative_get(derivative, deriv_data=values)
      energy = values(1, 1, 1)
      DO i = 1, 5
         derivative => xc_dset_get_derivative(derivatives, [labels(i)])
         CALL xc_derivative_get(derivative, deriv_data=values)
         gradient(i) = values(1, 1, 1) - 0.125_dp
         DO j = i, 5
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)])
            CALL xc_derivative_get(derivative, deriv_data=values)
            hessian(i, j) = values(1, 1, 1) - 0.125_dp
            IF (order == 1) hessian(i, j) = 0.0_dp
            hessian(j, i) = hessian(i, j)
         END DO
      END DO
      CALL xc_dset_release(derivatives)
      CALL xc_rho_set_release(rho_set)
   END SUBROUTINE evaluate

! **************************************************************************************************
!> \brief Check native TPSS derivatives at stationary density points and below the von Weizsaecker bound.
! **************************************************************************************************
   SUBROUTINE check_tpss_zero_gradient()
      REAL(dp), PARAMETER :: step = 1.e-5_dp, tau_scales(3) = [0.2_dp, 1.0_dp, 2.0_dp]

      INTEGER                                            :: axis, configuration
      REAL(dp)                                           :: energy, error, gradient(3), minus, plus, &
                                                            scratch(3), tau_unif, trial(3), x(3)

      error = 0.0_dp
      x(1) = 0.4_dp
      tau_unif = 0.3_dp*(3.0_dp*pi**2)**(2.0_dp/3.0_dp)*x(1)**(5.0_dp/3.0_dp)
      DO configuration = 1, SIZE(tau_scales)
         x(2) = 0.0_dp
         x(3) = tau_scales(configuration)*tau_unif
         CALL evaluate_tpss_point(x, energy, gradient)
         IF (ABS(gradient(2)) > 1.e-13_dp) ERROR STOP 'TPSS has a nonzero derivative at zero density gradient'
         DO axis = 1, 3, 2
            trial(:) = x(:)
            trial(axis) = x(axis) + step
            CALL evaluate_tpss_point(trial, plus, scratch)
            trial(axis) = x(axis) - step
            CALL evaluate_tpss_point(trial, minus, scratch)
            error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gradient(axis)))
         END DO
         trial = x
         trial(2) = 1.e-100_dp
         CALL evaluate_tpss_point(trial, plus, scratch)
         IF (ABS(plus - energy) > 1.e-13_dp .OR. ABS(scratch(2)) > 1.e-20_dp) THEN
            ERROR STOP 'TPSS does not approach its zero-gradient limit continuously'
         END IF
         x(2) = 1.e-4_dp
         CALL evaluate_tpss_point(x, energy, gradient)
         trial = x
         trial(2) = x(2) + step
         CALL evaluate_tpss_point(trial, plus, scratch)
         trial(2) = x(2) - step
         CALL evaluate_tpss_point(trial, minus, scratch)
         error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gradient(2)))
      END DO
      ! NLCC can give tau below |grad rho|^2/(8*rho). Check the projection Jacobian.
      x = [0.4_dp, 1.2_dp, 0.05_dp]
      CALL evaluate_tpss_point(x, energy, gradient)
      DO axis = 1, 3
         trial = x
         trial(axis) = x(axis) + step
         CALL evaluate_tpss_point(trial, plus, scratch)
         trial(axis) = x(axis) - step
         CALL evaluate_tpss_point(trial, minus, scratch)
         error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gradient(axis)))
      END DO
      ! Negative Fourier-interpolated tau must not discard a finite-density energy.
      DO configuration = 1, 2
         x = [0.4_dp, 1.2_dp, -0.05_dp]
         IF (configuration == 2) x(2) = 0.0_dp
         CALL evaluate_tpss_point(x, energy, gradient)
         IF (ABS(energy) < 1.e-4_dp .OR. gradient(3) /= 0.0_dp) THEN
            ERROR STOP 'TPSS negative-tau continuation is not finite and constant in tau'
         END IF
         DO axis = 1, 3
            IF (axis == 2 .AND. configuration == 2) CYCLE
            trial = x
            trial(axis) = x(axis) + step
            CALL evaluate_tpss_point(trial, plus, scratch)
            trial(axis) = x(axis) - step
            CALL evaluate_tpss_point(trial, minus, scratch)
            error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gradient(axis)))
         END DO
      END DO
      x = [0.4_dp, 1.2_dp, 0.0_dp]
      CALL evaluate_tpss_point(x, energy, gradient)
      trial = x
      trial(3) = 1.e-10_dp
      CALL evaluate_tpss_point(trial, plus, scratch)
      trial(3) = -1.e-10_dp
      CALL evaluate_tpss_point(trial, minus, scratch)
      IF (MAX(ABS(plus - energy), ABS(minus - energy)) > 1.e-9_dp) THEN
         ERROR STOP 'TPSS energy is discontinuous through zero kinetic density'
      END IF
      WRITE (*, '(A,ES15.6)') 'TPSS limiting-density first-derivative error:', error
      IF (error > 3.e-8_dp) ERROR STOP 'TPSS limiting-density potential is not the energy derivative'
   END SUBROUTINE check_tpss_zero_gradient

! **************************************************************************************************
!> \brief Check screened exchange limits and gradient scaling against energy differences.
! **************************************************************************************************
   SUBROUTINE check_xwpbe_limits()
      REAL(dp), PARAMETER :: reduced_gradients(3) = [0.0_dp, 0.2_dp, 12.0_dp], step = 1.e-5_dp

      INTEGER                                            :: axis, configuration, range_case
      REAL(dp)                                           :: energy, error, gr(3), gs(5), &
                                                            hessian(5, 5), minus, plus, &
                                                            scratchr(3), scratchs(5), trialr(3), &
                                                            trials(5), xr(3), xs(5)

      error = 0.0_dp
      CALL section_vals_val_set(functional, 'XWPBE%SCALE_X', r_val=-0.25_dp)
      CALL section_vals_val_set(functional, 'XWPBE%SCALE_X0', r_val=1.0_dp)
      DO range_case = 1, 2
         CALL section_vals_val_set(functional, 'XWPBE%OMEGA', r_val=0.11_dp*REAL(range_case - 1, dp))
         DO configuration = 1, SIZE(reduced_gradients)
            xr = [0.4_dp, 0.0_dp, 0.5_dp]
            xr(2) = reduced_gradients(configuration)*2.0_dp*(3.0_dp*pi**2)**(1.0_dp/3.0_dp)*xr(1)**(4.0_dp/3.0_dp)
            CALL evaluate_tpss_point(xr, energy, gr)
            DO axis = 1, 2
               IF (axis == 2 .AND. configuration == 1) CYCLE
               trialr = xr; trialr(axis) = xr(axis) + step
               CALL evaluate_tpss_point(trialr, plus, scratchr)
               trialr(axis) = xr(axis) - step
               CALL evaluate_tpss_point(trialr, minus, scratchr)
               error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gr(axis))/(1.0_dp + ABS(gr(axis))))
            END DO
            IF (configuration == 1) THEN
               IF (ABS(gr(2)) > 1.e-13_dp) ERROR STOP 'XWPBE zero-gradient potential is not stationary'
               trialr = xr; trialr(2) = 1.e-8_dp
               CALL evaluate_tpss_point(trialr, plus, scratchr)
               IF (ABS(plus - energy) > 1.e-12_dp) ERROR STOP 'XWPBE zero-gradient energy is discontinuous'
            END IF
            xs = [0.3_dp, 0.2_dp, 0.3_dp, 0.0_dp, 0.0_dp]
            xs(4) = reduced_gradients(configuration)*2.0_dp*(3.0_dp*pi**2)**(1.0_dp/3.0_dp)*(2.0_dp*xs(1))**(4.0_dp/3.0_dp)/2.0_dp
            xs(5) = reduced_gradients(configuration)*2.0_dp*(3.0_dp*pi**2)**(1.0_dp/3.0_dp)*(2.0_dp*xs(2))**(4.0_dp/3.0_dp)/2.0_dp
            CALL evaluate(xs, energy, gs, hessian, derivative_order=1)
            DO axis = 1, 5
               IF (axis >= 4 .AND. configuration == 1) CYCLE
               trials = xs; trials(axis) = xs(axis) + step
               CALL evaluate(trials, plus, scratchs, hessian, derivative_order=1)
               trials(axis) = xs(axis) - step
               CALL evaluate(trials, minus, scratchs, hessian, derivative_order=1)
               error = MAX(error, ABS((plus - minus)/(2.0_dp*step) - gs(axis))/(1.0_dp + ABS(gs(axis))))
            END DO
    IF (configuration == 1 .AND. MAXVAL(ABS(gs(4:5))) > 1.e-13_dp) ERROR STOP 'XWPBE spin zero-gradient potential is not stationary'
         END DO
      END DO
      WRITE (*, '(A,ES15.6)') 'XWPBE limiting/large-gradient first-derivative error:', error
      IF (error > 3.e-8_dp) ERROR STOP 'XWPBE potential is not the derivative of its scaled-gradient energy'
   END SUBROUTINE check_xwpbe_limits

! **************************************************************************************************
!> \brief Check the XWPBE second derivatives of the closed-shell and the spin-polarized functional
!>        against central differences of the first derivatives, also next to the switches of the
!>        functional at the reduced gradients 0.08 and 8.3.
! **************************************************************************************************
   SUBROUTINE check_xwpbe_second_derivatives()
      REAL(dp), PARAMETER :: densities(2) = [0.4_dp, 1.e-3_dp], &
         reduced_gradients(7) = [0.079_dp, 0.081_dp, 0.5_dp, 2.0_dp, 8.29_dp, 8.31_dp, 12.0_dp], &
         relative_step = 1.e-5_dp

      INTEGER                                            :: axis, configuration, density_case, i, j
      REAL(dp) :: energy, error, gm(5), gp(5), gr(3), gs(5), hessian(5, 5), hessianr(3, 3), &
         reference(5, 5), scratch(5, 5), step, trial(5), xr(3), xs(5)

      error = 0.0_dp
      CALL section_vals_val_set(functional, 'XWPBE%SCALE_X', r_val=-0.25_dp)
      CALL section_vals_val_set(functional, 'XWPBE%SCALE_X0', r_val=1.0_dp)
      CALL section_vals_val_set(functional, 'XWPBE%OMEGA', r_val=0.11_dp)
      DO density_case = 1, SIZE(densities)
         DO configuration = 1, SIZE(reduced_gradients)
            ! closed shell: x = (rho, |grad rho|, tau)
            xr = [densities(density_case), 0.0_dp, 0.5_dp]
            xr(2) = reduced_gradients(configuration)*2.0_dp*(3.0_dp*pi**2)**(1.0_dp/3.0_dp)*xr(1)**(4.0_dp/3.0_dp)
            CALL evaluate_tpss_point(xr, energy, gr, hessianr)
            reference = 0.0_dp
            DO axis = 1, 2
               step = relative_step*xr(axis)
               IF (axis == 2) step = relative_step*(xr(2) + xr(1)**(4.0_dp/3.0_dp))
               trial(1:3) = xr; trial(axis) = xr(axis) + step
               CALL evaluate_tpss_point(trial(1:3), energy, gp(1:3))
               trial(axis) = xr(axis) - step
               CALL evaluate_tpss_point(trial(1:3), energy, gm(1:3))
               reference(1:2, axis) = (gp(1:2) - gm(1:2))/(2.0_dp*step)
            END DO
            DO i = 1, 2
               DO j = 1, 2
                  error = MAX(error, ABS(hessianr(i, j) - reference(i, j))/SQRT(ABS(reference(i, i)*reference(j, j))))
               END DO
            END DO
            ! spin polarized: x = (rho_a, rho_b, |grad rho|, |grad rho_a|, |grad rho_b|), XWPBE has no
            ! terms in |grad rho| and no mixed alpha-beta terms
            xs = [densities(density_case), 0.5_dp*densities(density_case), 0.0_dp, 0.0_dp, 0.0_dp]
            xs(4:5) = reduced_gradients(configuration)*(3.0_dp*pi**2)**(1.0_dp/3.0_dp)*(2.0_dp*xs(1:2))**(4.0_dp/3.0_dp)
            CALL evaluate(xs, energy, gs, hessian)
            DO axis = 1, 5
               IF (axis == 3) CYCLE
               step = relative_step*xs(axis)
               IF (axis >= 4) step = relative_step*(xs(axis) + xs(axis - 3)**(4.0_dp/3.0_dp))
               trial = xs; trial(axis) = xs(axis) + step
               CALL evaluate(trial, energy, gp, scratch, derivative_order=1)
               trial(axis) = xs(axis) - step
               CALL evaluate(trial, energy, gm, scratch, derivative_order=1)
               reference(:, axis) = (gp - gm)/(2.0_dp*step)
            END DO
            DO i = 1, 5
               DO j = 1, 5
                  IF (i == 3 .OR. j == 3) CYCLE
                  IF (MOD(i, 3) /= MOD(j, 3) .AND. ABS(hessian(i, j)) > 0.0_dp) THEN
                     ERROR STOP 'XWPBE has a second derivative that mixes the spins'
                  END IF
                  IF (MOD(i, 3) /= MOD(j, 3)) CYCLE
                  error = MAX(error, ABS(hessian(i, j) - reference(i, j))/SQRT(ABS(reference(i, i)*reference(j, j))))
               END DO
            END DO
         END DO
      END DO
      WRITE (*, '(A,ES15.6)') 'XWPBE second-derivative error:', error
      IF (error > 1.e-6_dp) ERROR STOP 'XWPBE kernel is not the derivative of its potential'
   END SUBROUTINE check_xwpbe_second_derivatives

! **************************************************************************************************
!> \brief Evaluate an unpolarized semilocal functional in density, gradient-norm and kinetic-density variables.
!> \param x ...
!> \param energy ...
!> \param gradient ...
!> \param hessian second derivatives, computed only if present
! **************************************************************************************************
   SUBROUTINE evaluate_tpss_point(x, energy, gradient, hessian)
      REAL(dp), INTENT(IN)                               :: x(3)
      REAL(dp), INTENT(OUT)                              :: energy, gradient(3)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: hessian(3, 3)

      INTEGER, PARAMETER :: labels(3) = [deriv_rho, deriv_norm_drho, deriv_tau]

      INTEGER                                            :: bounds(2, 3), i, j, order
      REAL(dp), POINTER                                  :: values(:, :, :)
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_derivative_type), POINTER                  :: derivative
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      order = 1
      IF (PRESENT(hessian)) order = 2
      bounds = 1
      needs = xc_functionals_get_needs(functional, lsd=.FALSE., calc_potential=.TRUE.)
      needs%tau = .TRUE.
      CALL xc_rho_set_create(rho_set, bounds, rho_cutoff=1.e-20_dp, tau_cutoff=1.e-20_dp)
      CALL xc_rho_set_atom_update(rho_set, needs, 1, bounds)
      rho_set%rho = x(1)
      rho_set%norm_drho = x(2)
      rho_set%tau = x(3)
      rho_set%has%rho = .TRUE.
      rho_set%has%norm_drho = .TRUE.
      rho_set%has%tau = .TRUE.
      CALL xc_dset_create(derivatives, local_bounds=bounds)
      DO i = 1, SIZE(labels)
         derivative => xc_dset_get_derivative(derivatives, [labels(i)], allocate_deriv=.TRUE.)
         CALL xc_derivative_get(derivative, deriv_data=values)
         values = 0.125_dp
         IF (order < 2) CYCLE
         DO j = i, SIZE(labels)
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)], allocate_deriv=.TRUE.)
            CALL xc_derivative_get(derivative, deriv_data=values)
            values = 0.125_dp
         END DO
      END DO
      CALL xc_functionals_eval(functional, lsd=.FALSE., rho_set=rho_set, deriv_set=derivatives, deriv_order=order)
      derivative => xc_dset_get_derivative(derivatives, [INTEGER::])
      CALL xc_derivative_get(derivative, deriv_data=values)
      energy = values(1, 1, 1)
      DO i = 1, SIZE(labels)
         derivative => xc_dset_get_derivative(derivatives, [labels(i)])
         CALL xc_derivative_get(derivative, deriv_data=values)
         gradient(i) = values(1, 1, 1) - 0.125_dp
         IF (order < 2) CYCLE
         DO j = i, SIZE(labels)
            derivative => xc_dset_get_derivative(derivatives, [labels(i), labels(j)])
            CALL xc_derivative_get(derivative, deriv_data=values)
            hessian(i, j) = values(1, 1, 1) - 0.125_dp
            hessian(j, i) = hessian(i, j)
         END DO
      END DO
      IF (.NOT. ieee_is_finite(energy) .OR. .NOT. ALL(ieee_is_finite(gradient))) THEN
         ERROR STOP 'TPSS energy or first derivative is nonfinite at a stationary density point'
      END IF
      CALL xc_dset_release(derivatives)
      CALL xc_rho_set_release(rho_set)
   END SUBROUTINE evaluate_tpss_point

#if defined (__LIBTORCH)
! **************************************************************************************************
!> \brief Mixed field curvature, an unused input, and retained ordinary gradients.
!>        The weighted energy sum(x*y) has joint response (dy,dx,0).
! **************************************************************************************************
   SUBROUTINE check_model_field_response()
      INTEGER                                            :: i
      REAL(dp)                                           :: expected(2, 3), expected_gradient(2, 3)
      REAL(dp), ALLOCATABLE                              :: motion(:, :), values(:, :)
      REAL(dp), POINTER                                  :: result(:, :)
      TYPE(torch_tensor_type)                            :: derivative, directions(3), fields(3), &
                                                            motion_tensor, response(3), scalar, &
                                                            values_tensor

      ALLOCATE (values, SOURCE=RESHAPE([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [2, 3]))
      ALLOCATE (motion, SOURCE=RESHAPE([0.2_dp, -0.7_dp, -0.3_dp, 0.4_dp, 0.8_dp, 0.5_dp], [2, 3]))
      expected(:, 1) = motion(:, 2)
      expected(:, 2) = motion(:, 1)
      expected(:, 3) = 0.0_dp
      expected_gradient = 0.0_dp
      expected_gradient(:, 1) = values(:, 2)
      expected_gradient(:, 2) = values(:, 1)
      CALL torch_use_cuda(.FALSE.)
      CALL torch_tensor_from_array(values_tensor, values, requires_grad=.TRUE.)
      CALL torch_tensor_from_array(motion_tensor, motion)
      DO i = 1, 3
         CALL torch_tensor_narrow(values_tensor, 0, i - 1, 1, fields(i))
         CALL torch_tensor_narrow(motion_tensor, 0, i - 1, 1, directions(i))
      END DO
      CALL torch_tensor_weighted_sum(fields(1), fields(2), scalar)
      CALL torch_tensor_hessian_product3(scalar, fields, directions, response)
      ! Returned storage must not alias borrowed direction buffers.
      motion = motion + 1.0_dp
      DO i = 1, 3
         NULLIFY (RESULT)
         CALL torch_tensor_data_ptr(response(i), RESULT)
         IF (MAXVAL(ABS(RESULT(:, 1) - expected(:, i))) > 1e-14_dp) ERROR STOP 'Joint model-field Hessian response failed'
         CALL torch_tensor_release(response(i))
      END DO
      CALL torch_tensor_backward_scalar(scalar)
      CALL torch_tensor_grad(values_tensor, derivative)
      NULLIFY (RESULT)
      CALL torch_tensor_data_ptr(derivative, RESULT)
      IF (MAXVAL(ABS(RESULT - expected_gradient)) > 1e-14_dp) ERROR STOP 'Response changed ordinary model gradients'
      CALL torch_tensor_release(derivative)
      CALL torch_tensor_release(scalar)
      CALL torch_tensor_weighted_sum(fields(1), directions(1), scalar)
      CALL torch_tensor_hessian_product3(scalar, fields, directions, response)
      DO i = 1, 3
         NULLIFY (RESULT)
         CALL torch_tensor_data_ptr(response(i), RESULT)
         IF (MAXVAL(ABS(RESULT)) > 1e-14_dp) ERROR STOP 'A linear model term has a nonzero second response'
         CALL torch_tensor_release(response(i))
      END DO
      CALL torch_tensor_release(scalar)
      DO i = 1, 3
         CALL torch_tensor_release(directions(i))
         CALL torch_tensor_release(fields(i))
      END DO
      CALL torch_tensor_release(values_tensor)
      CALL torch_tensor_release(motion_tensor)
      CALL torch_use_cuda(.TRUE.)
   END SUBROUTINE check_model_field_response
#endif

END PROGRAM xc_semilocal_unittest

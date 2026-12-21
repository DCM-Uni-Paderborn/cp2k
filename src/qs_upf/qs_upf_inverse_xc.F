!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Mixed-quadrature XC residual in the reconstructed Gaussian representation.
!>        The exact point density uses the defining PW inverse and the original Q functions.
!>        The background is supplied by the caller with its interpolation adjoint retained.
!>        Keep complete scalar descriptors for nonlocal XC, but evaluate orbitals in bounded blocks.
! **************************************************************************************************
MODULE qs_upf_inverse_xc
   USE cell_types,                      ONLY: cell_type
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_get_rval,&
                                              section_vals_get_subs_vals,&
                                              section_vals_get_subs_vals2,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_comm_type
   USE pw_grid_types,                   ONLY: PW_MODE_LOCAL,&
                                              pw_grid_type
   USE pw_grids,                        ONLY: pw_grid_compare
   USE pw_methods,                      ONLY: pw_laplace,&
                                              pw_transfer
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_spline_utils,                 ONLY: pw_spline_scale_deriv
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_native_grid_interpolation,    ONLY: interpolate_native_grid_batch,&
                                              native_grid_batch_adjoint,&
                                              native_grid_batch_response
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_block_size,&
                                              qs_upf_inverse_evaluate
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_inverse_atom_grid_type
   USE qs_upf_inverse_augmentation,     ONLY: qs_upf_inverse_augmentation_collocate,&
                                              qs_upf_inverse_augmentation_integrate,&
                                              qs_upf_inverse_augmentation_point,&
                                              qs_upf_inverse_augmentation_response,&
                                              qs_upf_inverse_augmentation_same_geometry
   USE qs_upf_inverse_density,          ONLY: qs_upf_inverse_kinetic_collocate,&
                                              qs_upf_inverse_kinetic_operator
   USE qs_upf_inverse_paw,              ONLY: qs_upf_inverse_paw_collocate,&
                                              qs_upf_inverse_paw_operator
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_orbitals_type,&
                                              qs_upf_inverse_type,&
                                              qs_upf_inverse_xc_type
   USE skala_density_constraints,       ONLY: &
        skala_atom_domain, skala_background_domain, skala_density_constraints_count, &
        skala_density_constraints_matches, skala_density_constraints_type, &
        skala_density_jumps_active, skala_density_samples_active, skala_density_samples_only, &
        skala_density_samples_put
   USE skala_env_types,                 ONLY: skala_gpw_state_type
   USE skala_gpw_functional,            ONLY: native_skala_uses_atom_composite_grid,&
                                              skala_gapw_atom_composite_energy,&
                                              xc_section_uses_native_skala_evaluator
   USE upf_inverse,                     ONLY: upf_inverse_kinetic_type
   USE upf_inverse_precision,           ONLY: upf_inverse_orbital_expectation
   USE upf_inverse_quadrature,          ONLY: upf_inverse_projector_density,&
                                              upf_inverse_semilocal_pair,&
                                              upf_inverse_semilocal_response,&
                                              upf_inverse_smooth_density
   USE xc_atom,                         ONLY: fill_rho_set,&
                                              vxc_of_r_new,&
                                              xc_2nd_deriv_of_r,&
                                              xc_rho_set_atom_update
   USE xc_derivative_set_types,         ONLY: xc_derivative_set_type,&
                                              xc_dset_create,&
                                              xc_dset_get_derivative,&
                                              xc_dset_release
   USE xc_derivative_types,             ONLY: xc_derivative_get,&
                                              xc_derivative_type
   USE xc_derivatives,                  ONLY: xc_functional_get_info,&
                                              xc_functionals_collect_floor_jumps,&
                                              xc_functionals_get_needs,&
                                              xc_functionals_select_floor_limits
   USE xc_input_constants,              ONLY: xc_deriv_collocate,&
                                              xc_deriv_pw,&
                                              xc_rho_no_smooth
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_type
   USE xc_rho_set_types,                ONLY: xc_rho_set_create,&
                                              xc_rho_set_release,&
                                              xc_rho_set_type
   USE xc_util,                         ONLY: xc_pw_derive,&
                                              xc_pw_smooth,&
                                              xc_requires_tmp_g
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   INTEGER(KIND=int_8), PARAMETER :: max_xc_field_bytes = 64_int_8*1024*1024

   TYPE qs_upf_inverse_frame_ref_type
      TYPE(qs_upf_inverse_type), POINTER :: frame => NULL()
   END TYPE qs_upf_inverse_frame_ref_type

   PUBLIC :: qs_upf_inverse_frame_ref_type, qs_upf_inverse_xc_type
   PUBLIC :: qs_upf_inverse_xc_evaluate, qs_upf_inverse_xc_response, &
             qs_upf_inverse_xc_model_response
   PUBLIC :: qs_upf_inverse_xc_grid_evaluate, qs_upf_inverse_xc_grid_response
   PUBLIC :: qs_upf_inverse_xc_grid_model_response
   PUBLIC :: qs_upf_inverse_xc_field_kernel, qs_upf_inverse_xc_semilocal_kernel_available
   PUBLIC :: qs_upf_inverse_xc_grid_kernel
   PUBLIC :: qs_upf_inverse_xc_derivative_available
   PUBLIC :: qs_upf_inverse_xc_pw_fields, qs_upf_inverse_xc_pw_adjoint, &
             qs_upf_inverse_xc_pw_response
   PUBLIC :: qs_upf_inverse_xc_pw_geometry

CONTAINS

! **************************************************************************************************
!> \brief Evaluate sum(w * (e_XC[n_exact] - e_XC[n_background])) and both density adjoints.
!>        Sum k-resolved densities before the nonlinear XC evaluation. Operators carry no k weight.
!>        The background covectors are negative and unweighted. The caller applies interpolation's
!>        transpose, the same partition weights and the native grid-gradient transpose.
!> \param frames Borrowed defining-quadrature inverse frames, in global k order.
!> \param augmentation Original real-space charge augmentation.
!> \param matrices Unweighted occupation density matrices, indexed (AO,AO,k,spin).
!> \param kweights Normalized mesh weights, applied once to the point density.
!> \param points Local Cartesian evaluation points, possibly empty.
!> \param weights Local atom quadrature measure including partition weights.
!> \param background_density Interpolated total XC density, including frozen core if present.
!> \param background_gradient Matching physical Cartesian gradients, indexed (point,axis,spin).
!> \param core_density Original frozen-core contribution to the exact point density.
!> \param core_gradient Its physical Cartesian gradient, with the same spin convention.
!> \param xc_section Native XC section supplying the functional and cutoffs.
!> \param lsd Native spin-polarization convention.
!> \param comm Communicator distributing the evaluation points.
!> \param state New local fields and potentials plus globally reduced direct AO operators.
!> \param energy Globally reduced residual energy.
!> \param kinetic Optional original kind-indexed valence kinetic kernels, independent of charge Q.
!> \param background_tau Matching interpolated background kinetic density, including prescribed core.
!> \param core_tau Prescribed frozen-core kinetic density in the exact fields, with the same spin convention.
!> \param atom_grid Complete local atom blocks required by the nonlocal Skala evaluator.
!> \param paw_reconstruction Optional PAW-only reference caches for the composite AE valence fields.
!> \param density_constraints Selected exact and background atomic descriptor derivatives for this geometry.
!> \param just_energy Evaluate the original energy without AO or background derivative assembly.
!> \param orbital_factors Optional original MO factors certified by the caller for this density.
!> \param background_laplacian Interpolated background density Laplacian.
!> \param core_laplacian Original model core density Laplacian.
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_evaluate(frames, augmentation, matrices, kweights, points, weights, &
                                         background_density, background_gradient, core_density, core_gradient, &
                                         xc_section, lsd, comm, state, energy, kinetic, background_tau, core_tau, atom_grid, &
                                         paw_reconstruction, density_constraints, just_energy, orbital_factors, &
                                         background_laplacian, core_laplacian, &
                                         skala_state)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      REAL(dp), INTENT(IN) :: kweights(:), points(:, :), weights(:), background_density(:, :), &
         background_gradient(:, :, :), core_density(:, :), core_gradient(:, :, :)
      TYPE(section_vals_type), POINTER                   :: xc_section
      LOGICAL, INTENT(IN)                                :: lsd
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_xc_type), INTENT(OUT)          :: state
      REAL(dp), INTENT(OUT)                              :: energy
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: background_tau(:, :), core_tau(:, :)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      TYPE(skala_density_constraints_type), OPTIONAL, &
         POINTER                                         :: density_constraints
      LOGICAL, INTENT(IN), OPTIONAL                      :: just_energy
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_factors
      REAL(dp), INTENT(IN), OPTIONAL                     :: background_laplacian(:, :), &
                                                            core_laplacian(:, :)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      COMPLEX(dp), ALLOCATABLE                           :: cached_gradient(:, :, :, :), &
                                                            cached_soft(:, :, :)
      INTEGER                                            :: nao, nk, np, nspin
      LOGICAL                                            :: energy_only, fields_only, &
                                                            geometry_fields, store_fields
      REAL(dp), ALLOCATABLE                              :: density_scale(:, :), ebackground(:), &
                                                            integration_weights(:)

      energy_only = .FALSE.
      IF (PRESENT(just_energy)) energy_only = just_energy
      fields_only = .FALSE.
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints)) fields_only = skala_density_samples_only(density_constraints)
      END IF
      nk = SIZE(frames)
      CPASSERT(nk > 0 .AND. SIZE(kweights) == nk)
      CPASSERT(ALL(kweights >= 0.0_dp))
      CPASSERT(ABS(SUM(kweights) - 1.0_dp) <= 128.0_dp*EPSILON(1.0_dp)*nk)
      CPASSERT(ASSOCIATED(frames(1)%frame))
      nao = SIZE(frames(1)%frame%coefficients, 2)
      np = SIZE(points, 2)
      nspin = SIZE(matrices, 4)
      CPASSERT(ALL(SHAPE(matrices) == [nao, nao, nk, nspin]))
      CPASSERT(SIZE(points, 1) == 3 .AND. SIZE(weights) == np)
      CPASSERT(ALL(SHAPE(background_density) == [np, nspin]))
      CPASSERT(ALL(SHAPE(background_gradient) == [np, 3, nspin]))
      CPASSERT(ALL(SHAPE(core_density) == [np, nspin]))
      CPASSERT(ALL(SHAPE(core_gradient) == [np, 3, nspin]))
      state%kinetic = PRESENT(kinetic)
      state%paw_reconstruction = PRESENT(paw_reconstruction)
      CPASSERT(state%kinetic .EQV. PRESENT(background_tau))
      CPASSERT(state%kinetic .EQV. PRESENT(core_tau))
      IF (state%kinetic) THEN
         CPASSERT(ALL(SHAPE(background_tau) == [np, nspin]))
         CPASSERT(ALL(SHAPE(core_tau) == [np, nspin]))
      END IF
      CPASSERT(PRESENT(core_laplacian) .EQV. PRESENT(background_laplacian))
      IF (PRESENT(core_laplacian)) THEN
         CPASSERT(.NOT. state%paw_reconstruction)
         CPASSERT(ALL(SHAPE(core_laplacian) == [np, nspin]))
         CPASSERT(ALL(SHAPE(background_laplacian) == [np, nspin]))
         ALLOCATE (state%laplacian, SOURCE=core_laplacian)
      END IF
      geometry_fields = .FALSE.
      IF (PRESENT(atom_grid)) THEN
         geometry_fields = ALLOCATED(atom_grid%inverse_values)
         CPASSERT(geometry_fields .EQV. ALLOCATED(atom_grid%inverse_gradients))
         IF (geometry_fields) THEN
            CPASSERT(ALL(SHAPE(atom_grid%inverse_values) == [np, nao, nk]))
            CPASSERT(ALL(SHAPE(atom_grid%inverse_gradients) == [np, nao, 3, nk]))
            CPASSERT(ALL(SHAPE(atom_grid%points) == SHAPE(points)))
            CPASSERT(ALL(atom_grid%points == points))
         END IF
      END IF
      ! Reuse only the orbital fields shared by the density and operator in this call.
      ! Larger point sets retain the original bounded-block evaluation.
      store_fields = .NOT. (energy_only .OR. fields_only .OR. geometry_fields) .AND. np > 0 .AND. &
                     64_int_8*INT(np, int_8)*nao*nk <= max_xc_field_bytes
      IF (store_fields .AND. .NOT. ALLOCATED(state%laplacian)) ALLOCATE (cached_soft(np, nao, nk), cached_gradient(np, nao, 3, nk))
      ALLOCATE (state%density(np, nspin), state%density_gradient(np, 3, nspin), state%tau(np, nspin))
      state%density(:, :) = core_density
      state%density_gradient(:, :, :) = core_gradient
      state%tau = 0.0_dp
      IF (state%kinetic) state%tau(:, :) = core_tau
      IF (PRESENT(orbital_factors)) THEN
         IF (.NOT. state%paw_reconstruction) ALLOCATE (density_scale(np, nspin))
      END IF
      CALL collocate_xc_fields(frames, augmentation, matrices, kweights, points, state%density, &
                               state%density_gradient, state%tau, kinetic, paw_reconstruction, atom_grid, &
                               cached_soft, cached_gradient, density_scale, orbital_factors, &
                               density_laplacian=state%laplacian)
      IF (ALLOCATED(density_scale)) THEN
         CALL refine_cancelled_density(frames, augmentation, kweights, points, core_density, &
                                       orbital_factors, density_scale, state%density, atom_grid)
      END IF
      IF (fields_only) THEN
         energy = 0.0_dp
         RETURN
      END IF
      IF (PRESENT(atom_grid)) THEN
         IF (ALLOCATED(atom_grid%background_weights)) THEN
            ALLOCATE (state%background_weights, SOURCE=atom_grid%background_weights)
         END IF
      END IF
      ALLOCATE (state%operators(nao, nao, nk, nspin), state%energy_density(np), &
                state%vdensity(np, nspin), state%vgradient(np, 3, nspin), &
                state%background_vdensity(np, nspin), state%background_vgradient(np, 3, nspin), &
                state%vtau(np, nspin), state%background_vtau(np, nspin), ebackground(np))
      IF (ALLOCATED(state%laplacian)) ALLOCATE (state%vlaplacian(np, nspin), state%background_vlaplacian(np, nspin))
      ALLOCATE (integration_weights(np))
      integration_weights(:) = weights
      IF (xc_section_uses_native_skala_evaluator(xc_section)) THEN
         CPASSERT(PRESENT(atom_grid) .AND. state%kinetic)
         CPASSERT(.NOT. ALLOCATED(state%laplacian))
         CALL evaluate_skala_residual(xc_section, comm, state, background_density, background_gradient, &
                                      background_tau, points, weights, atom_grid, frames(1)%frame%positions, energy, &
                                      density_constraints, energy_only, &
                                      skala_state=skala_state)
         ! Skala supplies derivatives of the complete weighted energy. Do not divide by
         ! quadrature weights, including at zero-weight rows used by its nonlocal descriptors.
         integration_weights = 1.0_dp
      ELSE
         CALL evaluate_xc_fields(xc_section, lsd, skala_atom_domain, state%density, state%density_gradient, &
                                 state%energy_density, state%vdensity, state%vgradient, &
                                 kinetic_density=state%tau, vkinetic=state%vtau, kinetic_available=state%kinetic, &
                                 density_constraints=density_constraints, atom_grid=atom_grid, &
                                 laplacian=state%laplacian, vlaplacian=state%vlaplacian)
         CALL evaluate_xc_fields(xc_section, lsd, skala_background_domain, background_density, background_gradient, &
                                 ebackground, state%background_vdensity, state%background_vgradient, &
                                 kinetic_density=background_tau, vkinetic=state%background_vtau, &
                                 density_constraints=density_constraints, atom_grid=atom_grid, &
                                 laplacian=background_laplacian, vlaplacian=state%background_vlaplacian)
         IF (ALLOCATED(state%background_weights)) THEN
            ALLOCATE (state%background_energy_density, SOURCE=ebackground)
         ELSE
            state%energy_density(:) = state%energy_density - ebackground
         END IF
         state%background_vdensity = -state%background_vdensity
         state%background_vgradient = -state%background_vgradient
         state%background_vtau = -state%background_vtau
         IF (ALLOCATED(state%laplacian)) state%background_vlaplacian = -state%background_vlaplacian
         energy = SUM(weights*state%energy_density)
         IF (ALLOCATED(state%background_weights)) THEN
            energy = energy - SUM(state%background_weights*state%background_energy_density)
         END IF
         CALL comm%sum(energy)
      END IF
      IF (energy_only) THEN
         ! Native energy-only callers leave rho_changed set. The next KS or force
         ! evaluation must rebuild these operators from the complete functional.
         state%operators = CMPLX(0.0_dp, 0.0_dp, dp)
         RETURN
      END IF
      CALL integrate_xc_fields(frames, augmentation, points, integration_weights, state%vdensity, &
                               state%vgradient, state%vtau, comm, state%operators, kinetic, paw_reconstruction, &
                               atom_grid, cached_soft, cached_gradient, state%vlaplacian)
   END SUBROUTINE qs_upf_inverse_xc_evaluate

! **************************************************************************************************
!> \brief Apply the complete atomic XC kernel at fixed geometry and feature layout.
!>        Differentiate both exact and background functionals, retaining their signed adjoints.
!>        Frozen-core fields in state have zero occupation-matrix response. This is a branchwise
!>        electronic response, not a geometry derivative or a selected nonsmooth limiting covector.
!> \param frames ...
!> \param augmentation ...
!> \param matrices_direction Unweighted Hermitian occupation-matrix direction.
!> \param kweights Mesh weights applied once in the field map, not in the returned AO operators.
!> \param points ...
!> \param weights ...
!> \param state Exact primitive fields from the original unperturbed functional.
!> \param background_density ...
!> \param background_gradient ...
!> \param background_tau ...
!> \param background_density_direction ...
!> \param background_gradient_direction ...
!> \param background_tau_direction ...
!> \param xc_section ...
!> \param comm ...
!> \param response Primitive-field directions, covector responses and direct AO kernel.
!>        The state records whether covectors already include quadrature weights.
!>        The negative background covectors still require the caller's interpolation transpose.
!> \param kinetic ...
!> \param atom_grid ...
!> \param paw_reconstruction ...
!> \param orbital_factors Optional certified original factors of the unperturbed density.
!> \param orbital_direction Matching original coefficient and occupation responses.
!> \param background_laplacian Base interpolated density Laplacian.
!> \param background_laplacian_direction Its signed density variation.
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_model_response(frames, augmentation, matrices_direction, kweights, points, weights, &
                                               state, background_density, background_gradient, background_tau, &
                                               background_density_direction, background_gradient_direction, &
                                               background_tau_direction, xc_section, comm, response, kinetic, &
                                               atom_grid, paw_reconstruction, orbital_factors, orbital_direction, &
                                               background_laplacian, background_laplacian_direction, &
                                               skala_state)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices_direction(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), weights(:)
      TYPE(qs_upf_inverse_xc_type), INTENT(IN)           :: state
      REAL(dp), INTENT(IN) :: background_density(:, :), background_gradient(:, :, :), &
         background_tau(:, :), background_density_direction(:, :), &
         background_gradient_direction(:, :, :), background_tau_direction(:, :)
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_xc_type), INTENT(OUT)          :: response
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN)    :: atom_grid
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_factors, orbital_direction
      REAL(dp), INTENT(IN), OPTIONAL :: background_laplacian(:, :), &
         background_laplacian_direction(:, :)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      COMPLEX(dp), ALLOCATABLE                           :: cached_gradient(:, :, :, :), &
                                                            cached_soft(:, :, :)
      INTEGER                                            :: nao, nk, np, ns
      LOGICAL                                            :: geometry_fields, model, &
                                                            semilocal_available, valid
      REAL(dp)                                           :: energy
      REAL(dp), ALLOCATABLE                              :: integration_weights(:)
      TYPE(qs_upf_inverse_xc_type)                       :: fields

      model = xc_section_uses_native_skala_evaluator(xc_section)
      CPASSERT(ALLOCATED(state%density))
      CPASSERT(state%kinetic .EQV. PRESENT(kinetic))
      IF (model) THEN
         CPASSERT(state%kinetic)
         CPASSERT(.NOT. ALLOCATED(state%laplacian))
      ELSE
         semilocal_available = qs_upf_inverse_xc_semilocal_kernel_available(xc_section, SIZE(state%density, 2) == 2)
         CPASSERT(semilocal_available)
      END IF
      CPASSERT(ALLOCATED(state%density_gradient))
      IF (state%kinetic) THEN
         CPASSERT(ALLOCATED(state%tau))
      END IF
      nk = SIZE(frames)
      CPASSERT(nk > 0 .AND. SIZE(kweights) == nk)
      CPASSERT(ALL(kweights >= 0.0_dp))
      CPASSERT(ABS(SUM(kweights) - 1.0_dp) <= 128.0_dp*EPSILON(1.0_dp)*nk)
      CPASSERT(ASSOCIATED(frames(1)%frame))
      nao = SIZE(frames(1)%frame%coefficients, 2)
      np = SIZE(points, 2)
      ns = SIZE(state%density, 2)
      CPASSERT(ns == 1 .OR. ns == 2)
      CPASSERT(ALL(SHAPE(matrices_direction) == [nao, nao, nk, ns]))
      CPASSERT(SIZE(points, 1) == 3 .AND. SIZE(weights) == np)
      CPASSERT(ALL(SHAPE(state%density) == [np, ns]))
      CPASSERT(ALL(SHAPE(state%density_gradient) == [np, 3, ns]))
      IF (state%kinetic) THEN
         CPASSERT(ALL(SHAPE(state%tau) == [np, ns]))
      END IF
      CPASSERT(ALL(SHAPE(background_density) == [np, ns]))
      CPASSERT(ALL(SHAPE(background_gradient) == [np, 3, ns]))
      CPASSERT(ALL(SHAPE(background_tau) == [np, ns]))
      CPASSERT(ALL(SHAPE(background_density_direction) == [np, ns]))
      CPASSERT(ALL(SHAPE(background_gradient_direction) == [np, 3, ns]))
      CPASSERT(ALL(SHAPE(background_tau_direction) == [np, ns]))
      CPASSERT(state%paw_reconstruction .EQV. PRESENT(paw_reconstruction))
      CPASSERT(ALL(SHAPE(atom_grid%points) == SHAPE(points)))
      CPASSERT(ALL(atom_grid%points == points))
      geometry_fields = ALLOCATED(atom_grid%inverse_values)
      CPASSERT(geometry_fields .EQV. ALLOCATED(atom_grid%inverse_gradients))
      IF (geometry_fields) THEN
         CPASSERT(ALL(SHAPE(atom_grid%inverse_values) == [np, nao, nk]))
         CPASSERT(ALL(SHAPE(atom_grid%inverse_gradients) == [np, nao, 3, nk]))
      ELSE IF (.NOT. ALLOCATED(state%laplacian) .AND. np > 0 .AND. &
               64_int_8*INT(np, int_8)*nao*nk <= max_xc_field_bytes) THEN
         ALLOCATE (cached_soft(np, nao, nk), cached_gradient(np, nao, 3, nk))
      END IF
      response%kinetic = state%kinetic
      response%paw_reconstruction = PRESENT(paw_reconstruction)
      response%weighted_adjoint = model
      IF (ALLOCATED(state%background_weights)) THEN
         ALLOCATE (response%background_weights, SOURCE=state%background_weights)
      END IF
      ALLOCATE (response%density(np, ns), response%density_gradient(np, 3, ns), response%tau(np, ns), &
                response%vdensity(np, ns), response%vgradient(np, 3, ns), response%vtau(np, ns), &
                response%background_vdensity(np, ns), response%background_vgradient(np, 3, ns), &
                response%background_vtau(np, ns), response%operators(nao, nao, nk, ns))
      response%density = 0.0_dp
      response%density_gradient = 0.0_dp
      response%tau = 0.0_dp
      IF (ALLOCATED(state%laplacian)) THEN
         CPASSERT(PRESENT(background_laplacian))
         CPASSERT(PRESENT(background_laplacian_direction))
         ALLOCATE (response%laplacian(np, ns), SOURCE=0.0_dp)
         ALLOCATE (response%vlaplacian(np, ns), response%background_vlaplacian(np, ns))
      END IF
      valid = PRESENT(orbital_factors) .EQV. PRESENT(orbital_direction)
      CPASSERT(valid)
      CALL collocate_xc_fields(frames, augmentation, matrices_direction, kweights, points, response%density, &
                               response%density_gradient, response%tau, kinetic, paw_reconstruction, atom_grid, &
                               cached_soft, cached_gradient, orbital_factors=orbital_factors, &
                               orbital_direction=orbital_direction, density_laplacian=response%laplacian)
      IF (ALLOCATED(state%background_weights)) THEN
         ALLOCATE (fields%background_weights, SOURCE=state%background_weights)
      END IF
      ALLOCATE (fields%density, SOURCE=state%density)
      ALLOCATE (fields%density_gradient, SOURCE=state%density_gradient)
      ALLOCATE (fields%tau(np, ns), SOURCE=0.0_dp)
      IF (state%kinetic) fields%tau(:, :) = state%tau
      IF (model) THEN
         ALLOCATE (fields%energy_density(np), fields%vdensity(np, ns), fields%vgradient(np, 3, ns), fields%vtau(np, ns), &
                   fields%background_vdensity(np, ns), fields%background_vgradient(np, 3, ns), fields%background_vtau(np, ns))
         CALL evaluate_skala_residual(xc_section, comm, fields, background_density, background_gradient, &
                                      background_tau, points, weights, atom_grid, frames(1)%frame%positions, energy, &
                                      just_energy=.FALSE., field_response=response, &
                                      background_density_direction=background_density_direction, &
                                      background_gradient_direction=background_gradient_direction, &
                                      background_tau_direction=background_tau_direction, &
                                      skala_state=skala_state)
      ELSE
         CALL qs_upf_inverse_xc_field_kernel(xc_section, state%density, state%density_gradient, fields%tau, &
                                             response%density, response%density_gradient, response%tau, &
                                             response%vdensity, response%vgradient, response%vtau, &
                                             state%laplacian, response%laplacian, response%vlaplacian)
         CALL qs_upf_inverse_xc_field_kernel(xc_section, background_density, background_gradient, background_tau, &
                                            background_density_direction, background_gradient_direction, background_tau_direction, &
                                             response%background_vdensity, response%background_vgradient, &
                                             response%background_vtau, &
                                             background_laplacian, background_laplacian_direction, &
                                             response%background_vlaplacian)
         response%background_vdensity = -response%background_vdensity
         response%background_vgradient = -response%background_vgradient
         response%background_vtau = -response%background_vtau
         IF (ALLOCATED(response%laplacian)) response%background_vlaplacian = -response%background_vlaplacian
      END IF
      ALLOCATE (integration_weights(np), SOURCE=1.0_dp)
      IF (.NOT. response%weighted_adjoint) integration_weights(:) = weights
      CALL integrate_xc_fields(frames, augmentation, points, integration_weights, response%vdensity, &
                               response%vgradient, response%vtau, comm, response%operators, kinetic, paw_reconstruction, &
                               atom_grid, cached_soft, cached_gradient, response%vlaplacian)
   END SUBROUTINE qs_upf_inverse_xc_model_response

! **************************************************************************************************
!> \brief Add the linear occupation-matrix contribution to the exact atomic primitive fields.
!>        The caller seeds frozen-core fields before this sum. Cache only fixed orbital fields.
!> \param frames ...
!> \param augmentation ...
!> \param matrices Unweighted Hermitian matrices, including signed response directions.
!> \param kweights Mesh weights applied once to the summed fields.
!> \param points ...
!> \param density ...
!> \param density_gradient ...
!> \param kinetic_density ...
!> \param kinetic ...
!> \param paw_reconstruction ...
!> \param atom_grid ...
!> \param cached_soft Optional storage shared with the following operator transpose.
!> \param cached_gradient ...
!> \param density_scale ...
!> \param orbital_factors Optional original factors certified for this density evaluation.
!> \param orbital_direction Matching original factor responses when matrices is a signed direction.
!> \param density_laplacian Optional density Laplacian to which the smooth and original Q contributions are added.
! **************************************************************************************************
   SUBROUTINE collocate_xc_fields(frames, augmentation, matrices, kweights, points, density, density_gradient, &
                                  kinetic_density, kinetic, paw_reconstruction, atom_grid, cached_soft, cached_gradient, &
                                  density_scale, orbital_factors, orbital_direction, density_laplacian)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :)
      REAL(dp), INTENT(INOUT)                            :: density(:, :), &
                                                            density_gradient(:, :, :), &
                                                            kinetic_density(:, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:), paw_reconstruction(:)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: cached_soft(:, :, :), &
                                                            cached_gradient(:, :, :, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: density_scale(:, :)
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_factors, orbital_direction
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: density_laplacian(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: orbital_gradient(:, :, :), &
                                                            projected(:, :), soft(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: orbital_laplacian(:, :)
      COMPLEX(dp), POINTER                               :: block_laplacian(:, :)
      INTEGER                                            :: block, hi, ik, lo, m, nao, nk, np, &
                                                            nproj, nspin, spin
      LOGICAL                                            :: geometry_fields
      REAL(dp), ALLOCATABLE :: gradient(:, :), reconstruction_density(:), &
         reconstruction_gradient(:, :), rho(:), tau(:), tau_augmentation(:)
      REAL(dp), ALLOCATABLE, TARGET                      :: laplacian(:)
      REAL(dp), POINTER                                  :: block_density_laplacian(:)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      nk = SIZE(frames)
      nao = SIZE(matrices, 1)
      np = SIZE(points, 2)
      nspin = SIZE(matrices, 4)
      IF (PRESENT(density_scale)) density_scale = ABS(density)
      block = qs_upf_inverse_block_size(frames(1)%frame)
      geometry_fields = .FALSE.
      IF (PRESENT(atom_grid)) geometry_fields = ALLOCATED(atom_grid%inverse_values)
      NULLIFY (block_laplacian, block_density_laplacian)
      IF (PRESENT(density_laplacian)) THEN
         IF (geometry_fields) geometry_fields = ALLOCATED(atom_grid%inverse_laplacians)
         ALLOCATE (orbital_laplacian(block, nao), laplacian(np))
      END IF
      CPASSERT(PRESENT(cached_soft) .EQV. PRESENT(cached_gradient))
      ALLOCATE (soft(block, nao), orbital_gradient(block, nao, 3), rho(np), gradient(np, 3), &
                tau(np), tau_augmentation(np))
      IF (PRESENT(paw_reconstruction)) ALLOCATE (reconstruction_density(np), reconstruction_gradient(np, 3))
      DO ik = 1, nk
         CPASSERT(ASSOCIATED(frames(ik)%frame))
         frame => frames(ik)%frame
         CPASSERT(SIZE(frame%coefficients, 2) == nao)
         DO lo = 1, np, block
            hi = MIN(np, lo + block - 1)
            m = hi - lo + 1
            IF (PRESENT(density_laplacian)) THEN
               block_laplacian => orbital_laplacian(:m, :)
               block_density_laplacian => laplacian(lo:hi)
            END IF
            IF (geometry_fields) THEN
               soft(:m, :) = atom_grid%inverse_values(lo:hi, :, ik)
               orbital_gradient(:m, :, :) = atom_grid%inverse_gradients(lo:hi, :, :, ik)
               IF (ASSOCIATED(block_laplacian)) block_laplacian = atom_grid%inverse_laplacians(lo:hi, :, ik)
            ELSE
               CALL qs_upf_inverse_evaluate(frame, points(:, lo:hi), soft(:m, :), orbital_gradient(:m, :, :), &
                                            laplacian=block_laplacian)
            END IF
            IF (PRESENT(cached_soft)) THEN
               cached_soft(lo:hi, :, ik) = soft(:m, :)
               cached_gradient(lo:hi, :, :, ik) = orbital_gradient(:m, :, :)
            END IF
            DO spin = 1, nspin
               IF (PRESENT(orbital_factors)) THEN
                  IF (PRESENT(orbital_direction)) THEN
                     CALL upf_inverse_smooth_density(soft(:m, :), orbital_gradient(:m, :, :), &
                                                     matrices(:, :, ik, spin), rho(lo:hi), gradient(lo:hi, :), tau(lo:hi), &
                                                     orbital_factors%coefficients(:, :, ik, spin), &
                                                     orbital_factors%occupations(:, ik, spin), &
                                                     orbital_direction%coefficients(:, :, ik, spin), &
                                                     orbital_direction%occupations(:, ik, spin), &
                                                     block_laplacian, block_density_laplacian)
                  ELSE
                     CALL upf_inverse_smooth_density(soft(:m, :), orbital_gradient(:m, :, :), &
                                                     matrices(:, :, ik, spin), rho(lo:hi), gradient(lo:hi, :), tau(lo:hi), &
                                                     orbital_factors%coefficients(:, :, ik, spin), &
                                                     orbital_factors%occupations(:, ik, spin), &
                                                     orbital_laplacian=block_laplacian, &
                                                     density_laplacian=block_density_laplacian)
                  END IF
               ELSE
                  CALL upf_inverse_smooth_density(soft(:m, :), orbital_gradient(:m, :, :), &
                                                  matrices(:, :, ik, spin), rho(lo:hi), gradient(lo:hi, :), tau(lo:hi), &
                                                  orbital_laplacian=block_laplacian, density_laplacian=block_density_laplacian)
               END IF
               density(lo:hi, spin) = density(lo:hi, spin) + kweights(ik)*rho(lo:hi)
               IF (PRESENT(density_scale)) THEN
                  density_scale(lo:hi, spin) = density_scale(lo:hi, spin) + kweights(ik)*ABS(rho(lo:hi))
               END IF
               density_gradient(lo:hi, :, spin) = density_gradient(lo:hi, :, spin) + &
                                                  kweights(ik)*gradient(lo:hi, :)
               IF (PRESENT(kinetic)) kinetic_density(lo:hi, spin) = kinetic_density(lo:hi, spin) + kweights(ik)*tau(lo:hi)
               IF (PRESENT(density_laplacian)) THEN
                  density_laplacian(lo:hi, spin) = density_laplacian(lo:hi, spin) + kweights(ik)*laplacian(lo:hi)
               END IF
            END DO
         END DO
         nproj = SIZE(frame%coefficients, 1)
         ALLOCATE (projected(nproj, nproj))
         DO spin = 1, nspin
            rho = 0.0_dp
            gradient = 0.0_dp
            CALL upf_inverse_projector_density(frame%coefficients, matrices(:, :, ik, spin), projected)
            IF (ALLOCATED(laplacian)) laplacian = 0.0_dp
            CALL qs_upf_inverse_augmentation_collocate(frame, augmentation, projected, rho, gradient, points, laplacian)
            IF (PRESENT(density_laplacian)) density_laplacian(:, spin) = density_laplacian(:, spin) + kweights(ik)*laplacian
            IF (PRESENT(paw_reconstruction)) THEN
               CALL qs_upf_inverse_paw_collocate(frame, paw_reconstruction, augmentation, points, matrices(:, :, ik, spin), &
                                                 reconstruction_density, reconstruction_gradient)
               rho(:) = rho + reconstruction_density
               gradient(:, :) = gradient + reconstruction_gradient
            END IF
            density(:, spin) = density(:, spin) + kweights(ik)*rho
            IF (PRESENT(density_scale)) density_scale(:, spin) = density_scale(:, spin) + kweights(ik)*ABS(rho)
            density_gradient(:, :, spin) = density_gradient(:, :, spin) + kweights(ik)*gradient
            IF (PRESENT(kinetic)) THEN
               CALL qs_upf_inverse_kinetic_collocate(frame, kinetic, points, matrices(:, :, ik, spin), tau_augmentation)
               IF (PRESENT(paw_reconstruction)) THEN
                  CALL qs_upf_inverse_kinetic_collocate(frame, paw_reconstruction, points, matrices(:, :, ik, spin), &
                                                        reconstruction_density)
                  tau_augmentation(:) = tau_augmentation + reconstruction_density
               END IF
               kinetic_density(:, spin) = kinetic_density(:, spin) + kweights(ik)*tau_augmentation
            END IF
         END DO
         DEALLOCATE (projected)
      END DO
   END SUBROUTINE collocate_xc_fields

! **************************************************************************************************
!> \brief Reevaluate cancelling signed point densities from their original orbital factors.
!>        The mathematical density and its existing adjoint are unchanged. Ordinary density-only
!>        sources and arbitrary signed response matrices retain the occupation-matrix evaluation.
!>        Compact point kernels include only augmentation centers within their radial support.
!> \param frames Original inverse frames in global k order.
!> \param augmentation Original charge kernels.
!> \param kweights Original k weights, applied once.
!> \param points Local Cartesian points.
!> \param fixed Original fixed core contribution.
!> \param orbitals Original coefficients and occupations of the current density.
!> \param density_scale Magnitudes of the separately collocated signed contributions.
!> \param density Point densities, replaced only where cancellation loses half the FP64 digits.
!> \param atom_grid Optional cached fixed-geometry soft fields.
! **************************************************************************************************
   SUBROUTINE refine_cancelled_density(frames, augmentation, kweights, points, fixed, orbitals, &
                                       density_scale, density, atom_grid)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), fixed(:, :)
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN)     :: orbitals
      REAL(dp), INTENT(IN)                               :: density_scale(:, :)
      REAL(dp), INTENT(INOUT)                            :: density(:, :)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid

      COMPLEX(dp), ALLOCATABLE                           :: fields(:, :, :), soft(:, :), &
                                                            soft_gradient(:, :, :)
      INTEGER                                            :: ik, nao, nk, nproj, point, spin
      INTEGER, ALLOCATABLE                               :: indices(:)
      LOGICAL                                            :: geometry_fields
      LOGICAL, ALLOCATABLE                               :: selected(:)
      REAL(dp), ALLOCATABLE                              :: charge(:, :), kernel(:, :)

      nao = SIZE(orbitals%coefficients, 1)
      nk = SIZE(frames)
      geometry_fields = .FALSE.
      IF (PRESENT(atom_grid)) geometry_fields = ALLOCATED(atom_grid%inverse_values)
      ALLOCATE (soft(1, nao), soft_gradient(1, nao, 3), selected(SIZE(density, 2)))
      DO point = 1, SIZE(density, 1)
         selected(:) = ABS(density(point, :)) <= SQRT(EPSILON(0.0_dp))*density_scale(point, :) .AND. &
                       density_scale(point, :) > 0.0_dp
         IF (.NOT. ANY(selected)) CYCLE
         CALL qs_upf_inverse_augmentation_point(frames(1)%frame, augmentation, points(:, point), indices, charge)
         nproj = SIZE(indices)
         ALLOCATE (fields(1 + nproj, nao, nk), kernel(1 + nproj, 1 + nproj))
         kernel = 0.0_dp
         kernel(1, 1) = 1.0_dp
         kernel(2:, 2:) = charge
         DO ik = 1, nk
            IF (geometry_fields) THEN
               fields(1, :, ik) = atom_grid%inverse_values(point, :, ik)
            ELSE
               CALL qs_upf_inverse_evaluate(frames(ik)%frame, points(:, point:point), soft, soft_gradient)
               fields(1, :, ik) = soft(1, :)
            END IF
            fields(2:, :, ik) = frames(ik)%frame%coefficients(indices, :)
         END DO
         DO spin = 1, SIZE(selected)
            IF (.NOT. selected(spin)) CYCLE
            density(point, spin) = upf_inverse_orbital_expectation(fields, kernel, &
                                                                   orbitals%coefficients(:, :, :, spin), &
                                                                   orbitals%occupations(:, :, spin), kweights, fixed(point, spin))
         END DO
         DEALLOCATE (indices, charge, fields, kernel)
      END DO
   END SUBROUTINE refine_cancelled_density

! **************************************************************************************************
!> \brief Hermitian transpose of the same exact atomic primitive-field map.
!>        Input covectors include quadrature weights when required. AO operators have no k weight.
!> \param frames ...
!> \param augmentation ...
!> \param points ...
!> \param integration_weights ...
!> \param vdensity ...
!> \param vgradient ...
!> \param vtau ...
!> \param comm ...
!> \param operators ...
!> \param kinetic ...
!> \param paw_reconstruction ...
!> \param atom_grid ...
!> \param cached_soft ...
!> \param cached_gradient ...
!> \param vlaplacian Optional Laplacian covector on the same quadrature.
! **************************************************************************************************
   SUBROUTINE integrate_xc_fields(frames, augmentation, points, integration_weights, vdensity, vgradient, vtau, &
                                  comm, operators, kinetic, paw_reconstruction, atom_grid, cached_soft, cached_gradient, vlaplacian)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      REAL(dp), INTENT(IN)                               :: points(:, :), integration_weights(:), &
                                                            vdensity(:, :), vgradient(:, :, :), &
                                                            vtau(:, :)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      COMPLEX(dp), INTENT(OUT)                           :: operators(:, :, :, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:), paw_reconstruction(:)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: cached_soft(:, :, :), &
                                                            cached_gradient(:, :, :, :)
      REAL(dp), INTENT(IN), OPTIONAL, TARGET             :: vlaplacian(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: kinetic_operator(:, :), &
                                                            orbital_gradient(:, :, :), &
                                                            partial(:, :), qoperator(:, :), &
                                                            soft(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: orbital_laplacian(:, :)
      COMPLEX(dp), POINTER                               :: block_laplacian(:, :)
      INTEGER                                            :: block, hi, ik, lo, m, nao, nk, np, &
                                                            nproj, nspin, spin
      LOGICAL                                            :: geometry_fields
      REAL(dp), POINTER                                  :: laplace_covector(:)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      nk = SIZE(frames)
      nao = SIZE(operators, 1)
      np = SIZE(points, 2)
      nspin = SIZE(operators, 4)
      block = qs_upf_inverse_block_size(frames(1)%frame)
      geometry_fields = .FALSE.
      IF (PRESENT(atom_grid)) geometry_fields = ALLOCATED(atom_grid%inverse_values)
      NULLIFY (block_laplacian, laplace_covector)
      IF (PRESENT(vlaplacian)) THEN
         IF (geometry_fields) geometry_fields = ALLOCATED(atom_grid%inverse_laplacians)
         ALLOCATE (orbital_laplacian(block, nao))
      END IF
      CPASSERT(PRESENT(cached_soft) .EQV. PRESENT(cached_gradient))
      ALLOCATE (soft(block, nao), orbital_gradient(block, nao, 3), partial(nao, nao))
      DO ik = 1, nk
         frame => frames(ik)%frame
         nproj = SIZE(frame%coefficients, 1)
         ALLOCATE (qoperator(nproj, nproj), kinetic_operator(nao, nao))
         operators(:, :, ik, :) = CMPLX(0.0_dp, 0.0_dp, dp)
         DO lo = 1, np, block
            hi = MIN(np, lo + block - 1)
            m = hi - lo + 1
            IF (PRESENT(vlaplacian)) block_laplacian => orbital_laplacian(:m, :)
            IF (geometry_fields) THEN
               soft(:m, :) = atom_grid%inverse_values(lo:hi, :, ik)
               orbital_gradient(:m, :, :) = atom_grid%inverse_gradients(lo:hi, :, :, ik)
               IF (ASSOCIATED(block_laplacian)) block_laplacian = atom_grid%inverse_laplacians(lo:hi, :, ik)
            ELSE IF (PRESENT(cached_soft)) THEN
               soft(:m, :) = cached_soft(lo:hi, :, ik)
               orbital_gradient(:m, :, :) = cached_gradient(lo:hi, :, :, ik)
            ELSE
               CALL qs_upf_inverse_evaluate(frame, points(:, lo:hi), soft(:m, :), orbital_gradient(:m, :, :), &
                                            laplacian=block_laplacian)
            END IF
            DO spin = 1, nspin
               IF (PRESENT(vlaplacian)) laplace_covector => vlaplacian(lo:hi, spin)
               CALL upf_inverse_semilocal_pair(soft(:m, :), soft(:m, :), &
                                               orbital_gradient(:m, :, :), orbital_gradient(:m, :, :), &
                                               integration_weights(lo:hi), vdensity(lo:hi, spin), &
                                               vgradient(lo:hi, :, spin), vtau(lo:hi, spin), partial, &
                                               left_laplacian=block_laplacian, right_laplacian=block_laplacian, &
                                               vlaplacian=laplace_covector)
               operators(:, :, ik, spin) = operators(:, :, ik, spin) + partial
            END DO
         END DO
         DO spin = 1, nspin
            ! Point owners can have different block counts, including none.
            CALL comm%sum(operators(:, :, ik, spin))
            IF (PRESENT(vlaplacian)) laplace_covector => vlaplacian(:, spin)
            CALL qs_upf_inverse_augmentation_integrate(frame, augmentation, vdensity(:, spin), &
                                                       vgradient(:, :, spin), qoperator, points, integration_weights, &
                                                       comm, vlaplacian=laplace_covector)
            operators(:, :, ik, spin) = operators(:, :, ik, spin) + &
                                        MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(qoperator, frame%coefficients))
            IF (PRESENT(paw_reconstruction)) THEN
               CALL qs_upf_inverse_paw_operator(frame, paw_reconstruction, augmentation, points, integration_weights, &
                                                vdensity(:, spin), vgradient(:, :, spin), kinetic_operator, comm)
               operators(:, :, ik, spin) = operators(:, :, ik, spin) + kinetic_operator
            END IF
            IF (PRESENT(kinetic)) THEN
               CALL qs_upf_inverse_kinetic_operator(frame, kinetic, points, integration_weights, vtau(:, spin), &
                                                    kinetic_operator, comm)
               operators(:, :, ik, spin) = operators(:, :, ik, spin) + kinetic_operator
               IF (PRESENT(paw_reconstruction)) THEN
                  CALL qs_upf_inverse_kinetic_operator(frame, paw_reconstruction, points, integration_weights, &
                                                       vtau(:, spin), kinetic_operator, comm)
                  operators(:, :, ik, spin) = operators(:, :, ik, spin) + kinetic_operator
               END IF
            END IF
            ! The atom-grid XC adjoint maps real potentials to a Hermitian AO operator.
            operators(:, :, ik, spin) = 0.5_dp*(operators(:, :, ik, spin) + &
                                                CONJG(TRANSPOSE(operators(:, :, ik, spin))))
         END DO
         DEALLOCATE (qoperator, kinetic_operator)
      END DO
   END SUBROUTINE integrate_xc_fields

! **************************************************************************************************
!> \brief Evaluate the complete Skala energy on the atomic grid, subtracting the background only for COMMON_GRID.
!>        Descriptor adjoints include integration weights. The radial base weights are fixed
!>        under geometry changes. Point, partition-weight and atom-coordinate responses remain.
!> \param xc_section ...
!> \param comm ...
!> \param state Exact fields and resulting weighted adjoints.
!> \param background_density ...
!> \param background_gradient ...
!> \param background_tau ...
!> \param points ...
!> \param weights ...
!> \param atom_grid Complete local atom blocks, including fixed radial base weights.
!> \param positions All original-coordinate atomic positions.
!> \param energy Globally reduced atomic energy contribution.
!> \param density_constraints ...
!> \param just_energy Evaluate the original energy without AO or background derivative assembly.
!> \param field_response Optional exact primitive direction and resulting signed covector responses.
!> \param background_density_direction ...
!> \param background_gradient_direction ...
!> \param background_tau_direction ...
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE evaluate_skala_residual(xc_section, comm, state, background_density, background_gradient, &
                                      background_tau, points, weights, atom_grid, positions, energy, &
                                      density_constraints, just_energy, field_response, background_density_direction, &
                                      background_gradient_direction, background_tau_direction, &
                                      skala_state)
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_xc_type), INTENT(INOUT)        :: state
      REAL(dp), INTENT(IN)                               :: background_density(:, :), &
                                                            background_gradient(:, :, :), &
                                                            background_tau(:, :), points(:, :), &
                                                            weights(:)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN)    :: atom_grid
      REAL(dp), INTENT(IN)                               :: positions(:, :)
      REAL(dp), INTENT(OUT)                              :: energy
      TYPE(skala_density_constraints_type), OPTIONAL, &
         POINTER                                         :: density_constraints
      LOGICAL, INTENT(IN)                                :: just_energy
      TYPE(qs_upf_inverse_xc_type), INTENT(INOUT), &
         OPTIONAL                                        :: field_response
      REAL(dp), INTENT(IN), OPTIONAL :: background_density_direction(:, :), &
         background_gradient_direction(:, :, :), background_tau_direction(:, :)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      INTEGER                                            :: atom, local_atom, np, ns, row, spin
      INTEGER(int_8), ALLOCATABLE                        :: sizes(:)
      INTEGER, ALLOCATABLE                               :: local_atoms(:)
      REAL(dp)                                           :: background_energy, scale
      REAL(dp), ALLOCATABLE :: atom_coords(:, :), atom_derivative(:, :), &
         background_atom_derivative(:, :), background_base_derivative(:), &
         background_point_derivative(:, :), background_weight_derivative(:), base_derivative(:), &
         base_weights(:), coords(:, :), density(:, :), density_direction(:, :), &
         density_response(:, :), gradient(:, :, :), gradient_direction(:, :, :), &
         gradient_response(:, :, :), grid_weights(:), point_derivative(:, :), tau(:, :), &
         tau_direction(:, :), tau_response(:, :), vdensity(:, :), vgradient(:, :, :), vtau(:, :), &
         weight_derivative(:)

      CPASSERT(PRESENT(background_density_direction) .EQV. PRESENT(field_response))
      CPASSERT(PRESENT(background_gradient_direction) .EQV. PRESENT(field_response))
      CPASSERT(PRESENT(background_tau_direction) .EQV. PRESENT(field_response))
      IF (PRESENT(field_response)) THEN
         CPASSERT(.NOT. just_energy)
      END IF
      np = SIZE(weights)
      ns = SIZE(state%density, 2)
      CPASSERT(ns == 1 .OR. ns == 2)
      CPASSERT(SIZE(atom_grid%atoms) == np)
      CPASSERT(ALL(SHAPE(atom_grid%points) == SHAPE(points)))
      CPASSERT(SIZE(positions, 2) == atom_grid%natom)
      local_atom = 0
      DO atom = 1, SIZE(positions, 2)
         IF (ANY(atom_grid%atoms == atom)) local_atom = local_atom + 1
      END DO
      ALLOCATE (local_atoms(local_atom), sizes(local_atom), atom_coords(3, local_atom), &
                density(np, 2), gradient(np, 3, 2), tau(np, 2), coords(3, np), &
                grid_weights(np), base_weights(np))
      row = 0
      local_atom = 0
      DO atom = 1, SIZE(positions, 2)
         IF (.NOT. ANY(atom_grid%atoms == atom)) CYCLE
         local_atom = local_atom + 1
         local_atoms(local_atom) = atom
         sizes(local_atom) = INT(COUNT(atom_grid%atoms == atom), int_8)
         CPASSERT(ALL(atom_grid%atoms(row + 1:row + INT(sizes(local_atom))) == atom))
         row = row + INT(sizes(local_atom))
         atom_coords(:, local_atom) = positions(:, atom)
      END DO
      CPASSERT(row == np)
      coords(:, :) = points
      grid_weights(:) = weights
      base_weights(:) = atom_grid%base_weights
      scale = 1.0_dp
      IF (ns == 1) scale = 0.5_dp
      DO spin = 1, 2
         density(:, spin) = scale*state%density(:, MIN(spin, ns))
         gradient(:, :, spin) = scale*state%density_gradient(:, :, MIN(spin, ns))
         tau(:, spin) = scale*state%tau(:, MIN(spin, ns))
      END DO
      IF (PRESENT(field_response)) THEN
         ALLOCATE (density_direction(np, 2), gradient_direction(np, 3, 2), tau_direction(np, 2))
         DO spin = 1, 2
            density_direction(:, spin) = scale*field_response%density(:, MIN(spin, ns))
            gradient_direction(:, :, spin) = scale*field_response%density_gradient(:, :, MIN(spin, ns))
            tau_direction(:, spin) = scale*field_response%tau(:, MIN(spin, ns))
         END DO
      END IF
      IF (just_energy) THEN
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, energy, &
                                               skala_state=skala_state)
      ELSE IF (PRESENT(field_response)) THEN
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, energy, vdensity, vgradient, vtau, &
                                               point_derivative, weight_derivative, base_derivative, atom_derivative, &
                                               .FALSE., skala_state, density_constraints, skala_atom_domain, local_atoms, &
                                               density_direction, gradient_direction, tau_direction, &
                                               density_response, gradient_response, tau_response)
      ELSE
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, energy, vdensity, vgradient, vtau, &
                                               point_derivative, weight_derivative, base_derivative, atom_derivative, &
                                               .FALSE., skala_state, density_constraints, skala_atom_domain, local_atoms)
      END IF
      IF (.NOT. just_energy) THEN
         DO spin = 1, ns
            IF (ns == 1) THEN
               state%vdensity(:, spin) = 0.5_dp*SUM(vdensity, DIM=2)
               state%vgradient(:, :, spin) = 0.5_dp*SUM(vgradient, DIM=3)
               state%vtau(:, spin) = 0.5_dp*SUM(vtau, DIM=2)
            ELSE
               state%vdensity(:, spin) = vdensity(:, spin)
               state%vgradient(:, :, spin) = vgradient(:, :, spin)
               state%vtau(:, spin) = vtau(:, spin)
            END IF
         END DO
      END IF
      IF (PRESENT(field_response)) THEN
         DO spin = 1, ns
            IF (ns == 1) THEN
               field_response%vdensity(:, spin) = 0.5_dp*SUM(density_response, DIM=2)
               field_response%vgradient(:, :, spin) = 0.5_dp*SUM(gradient_response, DIM=3)
               field_response%vtau(:, spin) = 0.5_dp*SUM(tau_response, DIM=2)
            ELSE
               field_response%vdensity(:, spin) = density_response(:, spin)
               field_response%vgradient(:, :, spin) = gradient_response(:, :, spin)
               field_response%vtau(:, spin) = tau_response(:, spin)
            END IF
         END DO
         DO spin = 1, 2
            density_direction(:, spin) = scale*background_density_direction(:, MIN(spin, ns))
            gradient_direction(:, :, spin) = scale*background_gradient_direction(:, :, MIN(spin, ns))
            tau_direction(:, spin) = scale*background_tau_direction(:, MIN(spin, ns))
         END DO
      END IF
      ! ATOM_COMPOSITE evaluates the model once on the physical fields. Only COMMON_GRID
      ! adds a smooth-grid energy and therefore needs the matching background subtraction.
      IF (native_skala_uses_atom_composite_grid(xc_section)) THEN
         state%weighted_adjoint = .TRUE.
         state%energy_density = 0.0_dp
         state%background_vdensity = 0.0_dp
         state%background_vgradient = 0.0_dp
         state%background_vtau = 0.0_dp
         IF (PRESENT(field_response)) THEN
            field_response%background_vdensity = 0.0_dp
            field_response%background_vgradient = 0.0_dp
            field_response%background_vtau = 0.0_dp
         END IF
         IF (just_energy) RETURN
         CALL MOVE_ALLOC(point_derivative, state%point_derivative)
         CALL MOVE_ALLOC(weight_derivative, state%weight_derivative)
         ALLOCATE (state%atom_derivative(3, SIZE(positions, 2)), SOURCE=0.0_dp)
         DO atom = 1, SIZE(local_atoms)
            state%atom_derivative(:, local_atoms(atom)) = atom_derivative(:, atom)
         END DO
         RETURN
      END IF
      DO spin = 1, 2
         density(:, spin) = scale*background_density(:, MIN(spin, ns))
         gradient(:, :, spin) = scale*background_gradient(:, :, MIN(spin, ns))
         tau(:, spin) = scale*background_tau(:, MIN(spin, ns))
      END DO
      IF (ALLOCATED(state%background_weights)) grid_weights(:) = state%background_weights
      IF (just_energy) THEN
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, background_energy, &
                                               skala_state=skala_state)
      ELSE IF (PRESENT(field_response)) THEN
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, background_energy, vdensity, vgradient, vtau, &
                                               background_point_derivative, background_weight_derivative, &
                                               background_base_derivative, background_atom_derivative, &
                                               .FALSE., skala_state, density_constraints, skala_background_domain, local_atoms, &
                                               density_direction, gradient_direction, tau_direction, &
                                               density_response, gradient_response, tau_response)
      ELSE
         CALL skala_gapw_atom_composite_energy(xc_section, comm, density, gradient, tau, coords, grid_weights, &
                                               base_weights, sizes, atom_coords, background_energy, vdensity, vgradient, vtau, &
                                               background_point_derivative, background_weight_derivative, &
                                               background_base_derivative, background_atom_derivative, &
                                               .FALSE., skala_state, density_constraints, skala_background_domain, local_atoms)
      END IF
      IF (.NOT. just_energy) THEN
         DO spin = 1, ns
            IF (ns == 1) THEN
               state%background_vdensity(:, spin) = -0.5_dp*SUM(vdensity, DIM=2)
               state%background_vgradient(:, :, spin) = -0.5_dp*SUM(vgradient, DIM=3)
               state%background_vtau(:, spin) = -0.5_dp*SUM(vtau, DIM=2)
            ELSE
               state%background_vdensity(:, spin) = -vdensity(:, spin)
               state%background_vgradient(:, :, spin) = -vgradient(:, :, spin)
               state%background_vtau(:, spin) = -vtau(:, spin)
            END IF
         END DO
      END IF
      IF (PRESENT(field_response)) THEN
         DO spin = 1, ns
            IF (ns == 1) THEN
               field_response%background_vdensity(:, spin) = -0.5_dp*SUM(density_response, DIM=2)
               field_response%background_vgradient(:, :, spin) = -0.5_dp*SUM(gradient_response, DIM=3)
               field_response%background_vtau(:, spin) = -0.5_dp*SUM(tau_response, DIM=2)
            ELSE
               field_response%background_vdensity(:, spin) = -density_response(:, spin)
               field_response%background_vgradient(:, :, spin) = -gradient_response(:, :, spin)
               field_response%background_vtau(:, spin) = -tau_response(:, spin)
            END IF
         END DO
      END IF
      state%weighted_adjoint = .TRUE.
      state%energy_density = 0.0_dp
      energy = energy - background_energy
      ALLOCATE (state%point_derivative(3, np), state%weight_derivative(np), state%atom_derivative(3, SIZE(positions, 2)))
      IF (just_energy) THEN
         state%vdensity = 0.0_dp
         state%vgradient = 0.0_dp
         state%vtau = 0.0_dp
         state%background_vdensity = 0.0_dp
         state%background_vgradient = 0.0_dp
         state%background_vtau = 0.0_dp
         state%point_derivative = 0.0_dp
         state%weight_derivative = 0.0_dp
         state%atom_derivative = 0.0_dp
         RETURN
      END IF
      state%point_derivative(:, :) = point_derivative - background_point_derivative
      IF (ALLOCATED(state%background_weights)) THEN
         state%weight_derivative(:) = weight_derivative
         ALLOCATE (state%background_weight_derivative, SOURCE=-background_weight_derivative)
      ELSE
         state%weight_derivative(:) = weight_derivative - background_weight_derivative
      END IF
      state%atom_derivative = 0.0_dp
      DO atom = 1, SIZE(local_atoms)
         state%atom_derivative(:, local_atoms(atom)) = atom_derivative(:, atom) - background_atom_derivative(:, atom)
      END DO
   END SUBROUTINE evaluate_skala_residual

! **************************************************************************************************
!> \brief Joint geometry response of the same XC residual at fixed occupation density matrices.
!>        Pair the physical and background measure responses with their respective energy densities.
!>        The defining PW quadrature supplies dW, including its own measure response.
!> \param frames ...
!> \param augmentation ...
!> \param matrices ...
!> \param kweights Fixed mesh weights.
!> \param points ...
!> \param weights ...
!> \param state Fields from the unperturbed evaluation.
!> \param point_response Motion of the local atom-grid points.
!> \param weights_response Response of the atom quadrature and partition measure.
!> \param atom_response Motion of every Gaussian and projector center.
!> \param cell_response Lattice response.
!> \param reduced_k_response Reduced Bloch-vector response, indexed (axis,k).
!> \param coefficients_response dW from each frame's original defining quadrature.
!> \param background_response Complete interpolation and source-field density response.
!> \param background_gradient_response Matching Cartesian-gradient response.
!> \param core_response Original frozen-core density response, with the same spin convention.
!> \param core_gradient_response Matching frozen-core gradient response.
!> \param comm ...
!> \param response Globally reduced XC energy response.
!> \param kinetic Same independent kind-indexed kernels as in the unperturbed evaluation.
!> \param background_tau_response Complete background kinetic-density response.
!> \param core_tau_response Prescribed frozen-core kinetic-density response.
!> \param paw_reconstruction Same optional PAW-only reconstruction caches as in the evaluation.
!> \param background_weights_response Response of the independently weighted FFT background.
!> \param background_laplacian_response Geometry derivative of the interpolated background Laplacian.
!> \param core_laplacian_response Geometry derivative of the exact core density Laplacian.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_response(frames, augmentation, matrices, kweights, points, weights, state, &
                                         point_response, weights_response, atom_response, cell_response, &
                                         reduced_k_response, coefficients_response, background_response, &
                                         background_gradient_response, core_response, core_gradient_response, comm, response, &
                                         kinetic, background_tau_response, core_tau_response, paw_reconstruction, &
                                         background_weights_response, background_laplacian_response, core_laplacian_response)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), weights(:)
      TYPE(qs_upf_inverse_xc_type), INTENT(IN), TARGET   :: state
      REAL(dp), INTENT(IN) :: point_response(:, :), weights_response(:), atom_response(:, :), &
         cell_response(3, 3), reduced_k_response(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coefficients_response(:, :, :)
      REAL(dp), INTENT(IN) :: background_response(:, :), background_gradient_response(:, :, :), &
         core_response(:, :), core_gradient_response(:, :, :)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      REAL(dp), INTENT(OUT)                              :: response
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: background_tau_response(:, :), &
                                                            core_tau_response(:, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      REAL(dp), INTENT(IN), OPTIONAL :: background_weights_response(:), &
         background_laplacian_response(:, :), core_laplacian_response(:, :)

      COMPLEX(dp), ALLOCATABLE :: dgradient(:, :, :), dqoperator(:, :, :), dsoft(:, :), &
         gradient(:, :, :), matrix(:, :), qoperator(:, :, :), soft(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: dlaplacian(:, :), laplacian(:, :)
      COMPLEX(dp), POINTER                               :: block_dlaplacian(:, :), &
                                                            block_laplacian(:, :)
      INTEGER                                            :: block, hi, ik, lo, m, nao, np, nproj, &
                                                            ns, share_augmentation, spin
      REAL(dp)                                           :: kinetic_response, local_response
      REAL(dp), ALLOCATABLE :: background_integration_weights(:), dtau(:), integration_weights(:), &
         reconstruction_density(:), reconstruction_gradient(:, :), &
         reconstruction_gradient_response(:, :), reconstruction_response(:), tau(:), zero(:), &
         zeros(:, :)
      REAL(dp), POINTER                                  :: laplace_covector(:)
      TYPE(qs_upf_inverse_type), POINTER                 :: frame

      np = SIZE(points, 2)
      nao = SIZE(matrices, 1)
      ns = SIZE(matrices, 4)
      CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
      CPASSERT(SIZE(weights_response) == np .AND. SIZE(weights) == np)
      CPASSERT(ALL(SHAPE(background_response) == SHAPE(state%vdensity)))
      CPASSERT(ALL(SHAPE(core_response) == SHAPE(state%vdensity)))
      CPASSERT(ALL(SHAPE(background_gradient_response) == SHAPE(state%vgradient)))
      CPASSERT(ALL(SHAPE(core_gradient_response) == SHAPE(state%vgradient)))
      CPASSERT(ALL(SHAPE(reduced_k_response) == [3, SIZE(frames)]))
      CPASSERT(state%kinetic .EQV. PRESENT(kinetic))
      CPASSERT(state%kinetic .EQV. PRESENT(background_tau_response))
      CPASSERT(state%kinetic .EQV. PRESENT(core_tau_response))
      CPASSERT(state%paw_reconstruction .EQV. PRESENT(paw_reconstruction))
      IF (state%kinetic) THEN
         CPASSERT(ALL(SHAPE(background_tau_response) == SHAPE(state%vtau)))
         CPASSERT(ALL(SHAPE(core_tau_response) == SHAPE(state%vtau)))
      END IF
      block = qs_upf_inverse_block_size(frames(1)%frame)
      ALLOCATE (soft(block, nao), gradient(block, nao, 3), dsoft(block, nao), dgradient(block, nao, 3), &
                matrix(nao, nao), tau(np), dtau(np), zero(np), zeros(np, 3))
      NULLIFY (block_laplacian, block_dlaplacian, laplace_covector)
      CPASSERT(ALLOCATED(state%laplacian) .EQV. PRESENT(core_laplacian_response))
      IF (.NOT. (ALLOCATED(state%laplacian) .EQV. PRESENT(background_laplacian_response))) THEN
         CPABORT("Inconsistent Laplacian response")
      END IF
      IF (ALLOCATED(state%laplacian)) ALLOCATE (laplacian(block, nao), dlaplacian(block, nao))
      IF (state%paw_reconstruction) ALLOCATE (reconstruction_density(np), reconstruction_gradient(np, 3), &
                                              reconstruction_response(np), reconstruction_gradient_response(np, 3))
      zero = 0.0_dp
      zeros = 0.0_dp
      ALLOCATE (integration_weights(np), background_integration_weights(np))
      integration_weights(:) = weights
      background_integration_weights(:) = weights
      IF (ALLOCATED(state%background_weights)) THEN
         CPASSERT(PRESENT(background_weights_response))
         CPASSERT(SIZE(background_weights_response) == np)
         background_integration_weights(:) = state%background_weights
      END IF
      IF (state%weighted_adjoint) THEN
         integration_weights = 1.0_dp
         background_integration_weights = 1.0_dp
         response = SUM(state%weight_derivative*weights_response) + SUM(state%point_derivative*point_response) + &
                    SUM(state%atom_derivative*atom_response)
         IF (ALLOCATED(state%background_weight_derivative)) THEN
            response = response + SUM(state%background_weight_derivative*background_weights_response)
         END IF
      ELSE
         response = SUM(weights_response*state%energy_density)
         IF (ALLOCATED(state%background_energy_density)) THEN
            response = response - SUM(background_weights_response*state%background_energy_density)
         END IF
      END IF
      DO spin = 1, SIZE(matrices, 4)
         response = response + SUM(integration_weights*(state%vdensity(:, spin)*core_response(:, spin) + &
                                                        SUM(state%vgradient(:, :, spin)*core_gradient_response(:, :, spin), DIM=2)))
         response = response + SUM(background_integration_weights*( &
                                   state%background_vdensity(:, spin)*background_response(:, spin) + &
                                   SUM(state%background_vgradient(:, :, spin)*background_gradient_response(:, :, spin), DIM=2)))
         IF (state%kinetic) THEN
            response = response + SUM(integration_weights*state%vtau(:, spin)*core_tau_response(:, spin))
            response = response + SUM(background_integration_weights* &
                                      state%background_vtau(:, spin)*background_tau_response(:, spin))
         END IF
      END DO
      IF (ALLOCATED(state%laplacian)) THEN
         DO spin = 1, SIZE(matrices, 4)
            response = response + SUM(integration_weights*state%vlaplacian(:, spin)*core_laplacian_response(:, spin))
            response = response + SUM(background_integration_weights* &
                                      state%background_vlaplacian(:, spin)*background_laplacian_response(:, spin))
         END DO
      END IF
      CALL comm%sum(response)
      share_augmentation = 1
      IF (SIZE(frames) > 1) THEN
         DO ik = 2, SIZE(frames)
            IF (qs_upf_inverse_augmentation_same_geometry(frames(1)%frame, frames(ik)%frame)) CYCLE
            share_augmentation = 0
            EXIT
         END DO
         CALL comm%min(share_augmentation)
      END IF
      DO ik = 1, SIZE(frames)
         frame => frames(ik)%frame
         nproj = SIZE(frame%coefficients, 1)
         IF (.NOT. ALLOCATED(qoperator)) ALLOCATE (qoperator(nproj, nproj, ns), dqoperator(nproj, nproj, ns))
         local_response = 0.0_dp
         DO lo = 1, np, block
            hi = MIN(np, lo + block - 1)
            m = hi - lo + 1
            IF (ALLOCATED(laplacian)) THEN
               block_laplacian => laplacian(:m, :)
               block_dlaplacian => dlaplacian(:m, :)
            END IF
            CALL qs_upf_inverse_evaluate(frame, points(:, lo:hi), soft(:m, :), gradient(:m, :, :), &
                                         dsoft(:m, :), dgradient(:m, :, :), point_response(:, lo:hi), atom_response, &
                                         cell_response, reduced_k_response(:, ik), coefficients_response(:, :, ik), &
                                         laplacian=block_laplacian, laplacian_response=block_dlaplacian)
            DO spin = 1, SIZE(matrices, 4)
               IF (ALLOCATED(laplacian)) laplace_covector => state%vlaplacian(lo:hi, spin)
               CALL upf_inverse_semilocal_response(soft(:m, :), soft(:m, :), &
                                                   gradient(:m, :, :), gradient(:m, :, :), integration_weights(lo:hi), &
                                                   state%vdensity(lo:hi, spin), state%vgradient(lo:hi, :, spin), &
                                                   state%vtau(lo:hi, spin), dsoft(:m, :), dsoft(:m, :), &
                                                   dgradient(:m, :, :), dgradient(:m, :, :), &
                                                   zero(lo:hi), zero(lo:hi), zeros(lo:hi, :), zero(lo:hi), matrix, &
                                                   left_laplacian=block_laplacian, right_laplacian=block_laplacian, &
                                                   vlaplacian=laplace_covector, left_laplacian_response=block_dlaplacian, &
                                                   right_laplacian_response=block_dlaplacian)
               local_response = local_response + kweights(ik)*REAL(SUM(matrices(:, :, ik, spin)*TRANSPOSE(matrix)), dp)
            END DO
         END DO
         CALL comm%sum(local_response)
         response = response + local_response
         DO spin = 1, ns
            ! Q and its geometry response are real-space projector blocks.
            ! The k-dependent coefficients enter only in the AO contraction below.
            IF (ik == 1 .OR. share_augmentation == 0) THEN
               IF (ALLOCATED(laplacian)) laplace_covector => state%vlaplacian(:, spin)
               CALL qs_upf_inverse_augmentation_integrate(frame, augmentation, state%vdensity(:, spin), &
                                                          state%vgradient(:, :, spin), qoperator(:, :, spin), points, &
                                                          integration_weights, comm, vlaplacian=laplace_covector)
               CALL qs_upf_inverse_augmentation_response(frame, augmentation, state%vdensity(:, spin), &
                                                         state%vgradient(:, :, spin), point_response, atom_response, &
                                                         cell_response, zero, zero, zeros, &
                                                         dqoperator(:, :, spin), points, integration_weights, comm, &
                                                         vlaplacian=laplace_covector)
            END IF
            matrix(:, :) = &
               MATMUL(CONJG(TRANSPOSE(coefficients_response(:, :, ik))), MATMUL(qoperator(:, :, spin), frame%coefficients)) + &
               MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(dqoperator(:, :, spin), frame%coefficients)) + &
               MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(qoperator(:, :, spin), coefficients_response(:, :, ik)))
            response = response + kweights(ik)*REAL(SUM(matrices(:, :, ik, spin)*TRANSPOSE(matrix)), dp)
            IF (state%paw_reconstruction) THEN
               CALL qs_upf_inverse_paw_collocate(frame, paw_reconstruction, augmentation, points, matrices(:, :, ik, spin), &
                                                 reconstruction_density, reconstruction_gradient, reconstruction_response, &
                                                 reconstruction_gradient_response, point_response, atom_response, cell_response, &
                                                 coefficients_response(:, :, ik))
               kinetic_response = SUM(integration_weights*(state%vdensity(:, spin)*reconstruction_response + &
                                                          SUM(state%vgradient(:, :, spin)*reconstruction_gradient_response, DIM=2)))
               CALL comm%sum(kinetic_response)
               response = response + kweights(ik)*kinetic_response
            END IF
            IF (state%kinetic) THEN
               CALL qs_upf_inverse_kinetic_collocate(frame, kinetic, points, matrices(:, :, ik, spin), tau, dtau, &
                                                     point_response, atom_response, cell_response, coefficients_response(:, :, ik))
               kinetic_response = SUM(integration_weights*state%vtau(:, spin)*dtau)
               CALL comm%sum(kinetic_response)
               response = response + kweights(ik)*kinetic_response
               IF (state%paw_reconstruction) THEN
                  CALL qs_upf_inverse_kinetic_collocate(frame, paw_reconstruction, points, matrices(:, :, ik, spin), tau, dtau, &
                                                      point_response, atom_response, cell_response, coefficients_response(:, :, ik))
                  kinetic_response = SUM(integration_weights*state%vtau(:, spin)*dtau)
                  CALL comm%sum(kinetic_response)
                  response = response + kweights(ik)*kinetic_response
               END IF
            END IF
         END DO
         IF (share_augmentation == 0) DEALLOCATE (qoperator, dqoperator)
      END DO
   END SUBROUTINE qs_upf_inverse_xc_response

! **************************************************************************************************
!> \brief Check whether all active semilocal components supply independent-field second derivatives.
!> \param xc_section Original complete XC section.
!> \param lsd Original physical spin convention.
!> \return True when every active component supplies a semilocal Hessian.
! **************************************************************************************************
   FUNCTION qs_upf_inverse_xc_semilocal_kernel_available(xc_section, lsd) RESULT(available)
      TYPE(section_vals_type), POINTER                   :: xc_section
      LOGICAL, INTENT(IN)                                :: lsd
      LOGICAL                                            :: available

      INTEGER                                            :: i, max_deriv
      LOGICAL                                            :: active
      TYPE(section_vals_type), POINTER                   :: component, functional

      available = .FALSE.
      IF (xc_section_uses_native_skala_evaluator(xc_section)) RETURN
      functional => section_vals_get_subs_vals(xc_section, 'XC_FUNCTIONAL')
      IF (.NOT. ASSOCIATED(functional)) RETURN
      i = 0
      DO
         i = i + 1
         component => section_vals_get_subs_vals2(functional, i_section=i)
         IF (.NOT. ASSOCIATED(component)) EXIT
         CALL section_vals_val_get(component, '_SECTION_PARAMETERS_', l_val=active)
         IF (.NOT. active) CYCLE
         max_deriv = -1
         CALL xc_functional_get_info(component, lsd=lsd, max_deriv=max_deriv)
         IF (max_deriv < 2) RETURN
      END DO
      available = .TRUE.
   END FUNCTION qs_upf_inverse_xc_semilocal_kernel_available

! **************************************************************************************************
!> \brief Apply the native pointwise XC Hessian to physical Cartesian primitive-field directions.
!>        Use owned, bounded point batches and the original density/gradient/tau cutoffs.
!>        Returned covector responses use unit point weights. Their caller applies its actual
!>        quadrature and the original field transpose. Frozen-core fields enter the base only.
!> \param xc_section Original complete XC section.
!> \param density Physical spin densities, point by spin.
!> \param gradient Physical Cartesian gradients, point by direction by spin.
!> \param kinetic Independent physical kinetic densities, zero when unused.
!> \param density_direction Signed density directions.
!> \param gradient_direction Corresponding Cartesian-gradient directions.
!> \param kinetic_direction Independent kinetic-density directions, zero when unused.
!> \param vdensity Density-covector response.
!> \param vgradient Cartesian-gradient-covector response.
!> \param vkinetic Kinetic-density-covector response.
!> \param laplacian Density Laplacian on the same points as density.
!> \param laplacian_direction Signed direction of the density Laplacian.
!> \param vlaplacian Laplacian-covector response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_field_kernel(xc_section, density, gradient, kinetic, density_direction, &
                                             gradient_direction, kinetic_direction, vdensity, vgradient, vkinetic, &
                                             laplacian, laplacian_direction, vlaplacian)
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(dp), INTENT(IN) :: density(:, :), gradient(:, :, :), kinetic(:, :), &
         density_direction(:, :), gradient_direction(:, :, :), kinetic_direction(:, :)
      REAL(dp), INTENT(OUT)                              :: vdensity(:, :), vgradient(:, :, :), &
                                                            vkinetic(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: laplacian(:, :), &
                                                            laplacian_direction(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: vlaplacian(:, :)

      INTEGER                                            :: block, bounds(2, 3), hi, lo, n, np, ns, &
                                                            spin
      LOGICAL                                            :: available, lsd, use_laplacian
      REAL(dp), ALLOCATABLE :: delta_drho(:, :, :, :), delta_laplace(:, :, :), delta_rho(:, :, :), &
         delta_tau(:, :, :), drho(:, :, :, :), laplace(:, :, :), rho(:, :, :), tau(:, :, :), &
         v_laplace(:, :, :), weights(:, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: vn(:, :, :), vt(:, :, :)
      REAL(dp), POINTER                                  :: vg(:, :, :, :)
      TYPE(section_vals_type), POINTER                   :: functional
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: base, delta

      np = SIZE(density, 1)
      ns = SIZE(density, 2)
      lsd = ns == 2
      CPASSERT(ns == 1 .OR. ns == 2)
      CPASSERT(ALL(SHAPE(gradient) == [np, 3, ns]))
      CPASSERT(ALL(SHAPE(kinetic) == [np, ns]))
      CPASSERT(ALL(SHAPE(density_direction) == [np, ns]))
      CPASSERT(ALL(SHAPE(gradient_direction) == [np, 3, ns]))
      CPASSERT(ALL(SHAPE(kinetic_direction) == [np, ns]))
      CPASSERT(ALL(SHAPE(vdensity) == [np, ns]))
      CPASSERT(ALL(SHAPE(vgradient) == [np, 3, ns]))
      CPASSERT(ALL(SHAPE(vkinetic) == [np, ns]))
      available = qs_upf_inverse_xc_semilocal_kernel_available(xc_section, lsd)
      CPASSERT(available)
      vdensity = 0.0_dp
      vgradient = 0.0_dp
      vkinetic = 0.0_dp
      functional => section_vals_get_subs_vals(xc_section, 'XC_FUNCTIONAL')
      needs = xc_functionals_get_needs(functional, lsd=lsd, calc_potential=.TRUE.)
      use_laplacian = needs%laplace_rho .OR. needs%laplace_rho_spin
      IF (PRESENT(vlaplacian)) vlaplacian = 0.0_dp
      IF (use_laplacian) THEN
         CPASSERT(PRESENT(laplacian) .AND. PRESENT(laplacian_direction))
         CPASSERT(PRESENT(vlaplacian))
         CPASSERT(ALL(SHAPE(laplacian) == [np, ns]))
         CPASSERT(ALL(SHAPE(laplacian_direction) == [np, ns]))
         CPASSERT(ALL(SHAPE(vlaplacian) == [np, ns]))
      END IF
      IF (np == 0) RETURN
      block = MIN(np, 2048)
      bounds = 1
      bounds(2, 1) = block
      ALLOCATE (rho(block, 1, ns), drho(4, block, 1, ns), tau(block, 1, ns), &
                delta_rho(block, 1, ns), delta_drho(4, block, 1, ns), delta_tau(block, 1, ns), &
                weights(block, 1), vn(block, 1, ns), vt(block, 1, ns), vg(3, block, 1, ns))
      IF (use_laplacian) ALLOCATE (laplace(block, 1, ns), delta_laplace(block, 1, ns), v_laplace(block, 1, ns))
      CALL xc_rho_set_create(base, bounds, rho_cutoff=section_get_rval(xc_section, 'DENSITY_CUTOFF'), &
                 drho_cutoff=section_get_rval(xc_section, 'GRADIENT_CUTOFF'), tau_cutoff=section_get_rval(xc_section, 'TAU_CUTOFF'))
      CALL xc_rho_set_atom_update(base, needs, ns, bounds)
      CALL xc_rho_set_create(delta, bounds, rho_cutoff=section_get_rval(xc_section, 'DENSITY_CUTOFF'), &
                 drho_cutoff=section_get_rval(xc_section, 'GRADIENT_CUTOFF'), tau_cutoff=section_get_rval(xc_section, 'TAU_CUTOFF'))
      CALL xc_rho_set_atom_update(delta, needs, ns, bounds)
      CALL xc_dset_create(derivatives, local_bounds=bounds)
      DO lo = 1, np, block
         hi = MIN(np, lo + block - 1)
         n = hi - lo + 1
         rho = 0.0_dp
         drho = 0.0_dp
         tau = 0.0_dp
         delta_rho = 0.0_dp
         delta_drho = 0.0_dp
         delta_tau = 0.0_dp
         weights = 0.0_dp
         rho(:n, 1, :) = density(lo:hi, :)
         tau(:n, 1, :) = kinetic(lo:hi, :)
         delta_rho(:n, 1, :) = density_direction(lo:hi, :)
         delta_tau(:n, 1, :) = kinetic_direction(lo:hi, :)
         DO spin = 1, ns
            drho(1:3, :n, 1, spin) = TRANSPOSE(gradient(lo:hi, :, spin))
            delta_drho(1:3, :n, 1, spin) = TRANSPOSE(gradient_direction(lo:hi, :, spin))
         END DO
         drho(4, :, 1, :) = SQRT(SUM(drho(1:3, :, 1, :)**2, DIM=1))
         delta_drho(4, :, 1, :) = SQRT(SUM(delta_drho(1:3, :, 1, :)**2, DIM=1))
         weights(:n, 1) = 1.0_dp
         IF (use_laplacian) THEN
            laplace = 0.0_dp
            delta_laplace = 0.0_dp
            laplace(:n, 1, :) = laplacian(lo:hi, :)
            delta_laplace(:n, 1, :) = laplacian_direction(lo:hi, :)
         END IF
         CALL fill_rho_set(base, lsd, ns, needs, rho, drho, tau, block, 1, laplace)
         CALL fill_rho_set(delta, lsd, ns, needs, delta_rho, delta_drho, delta_tau, block, 1, delta_laplace)
         vn = 0.0_dp
         vg = 0.0_dp
         vt = 0.0_dp
         CALL xc_2nd_deriv_of_r(base, delta, xc_section, derivatives, weights, vn, vg, vt, vlaplacian=v_laplace)
         vdensity(lo:hi, :) = vn(:n, 1, :)
         vkinetic(lo:hi, :) = vt(:n, 1, :)
         IF (use_laplacian) vlaplacian(lo:hi, :) = v_laplace(:n, 1, :)
         DO spin = 1, ns
            vgradient(lo:hi, :, spin) = TRANSPOSE(vg(:, :n, 1, spin))
         END DO
      END DO
      CALL xc_dset_release(derivatives)
      CALL xc_rho_set_release(base)
      CALL xc_rho_set_release(delta)
      DEALLOCATE (vn, vg, vt)
   END SUBROUTINE qs_upf_inverse_xc_field_kernel

! **************************************************************************************************
!> \brief Native semilocal XC evaluation with unweighted density, gradient and kinetic covectors.
!> \param xc_section ...
!> \param lsd ...
!> \param domain Exact atomic or interpolated background evaluation domain.
!> \param density ...
!> \param gradient ...
!> \param energy_density ...
!> \param vdensity ...
!> \param vgradient ...
!> \param kinetic_density Optional independent kinetic density, with factor one half.
!> \param vkinetic Optional potential conjugate to kinetic density.
!> \param kinetic_available Optional explicit availability flag for allocated zero placeholders.
!> \param density_constraints Owned physical descriptor targets and first-derivative weights.
!> \param atom_grid Original global atom and row mapping for selected local samples.
!> \param laplacian Density Laplacian when requested by the functional.
!> \param vlaplacian Derivative with respect to the spin density Laplacians.
! **************************************************************************************************
   SUBROUTINE evaluate_xc_fields(xc_section, lsd, domain, density, gradient, energy_density, vdensity, vgradient, &
                                 kinetic_density, vkinetic, kinetic_available, density_constraints, atom_grid, &
                                 laplacian, vlaplacian)
      TYPE(section_vals_type), POINTER                   :: xc_section
      LOGICAL, INTENT(IN)                                :: lsd
      INTEGER, INTENT(IN)                                :: domain
      REAL(dp), INTENT(IN)                               :: density(:, :), gradient(:, :, :)
      REAL(dp), INTENT(OUT)                              :: energy_density(:), vdensity(:, :), &
                                                            vgradient(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: kinetic_density(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: vkinetic(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: kinetic_available
      TYPE(skala_density_constraints_type), OPTIONAL, &
         POINTER                                         :: density_constraints
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid
      REAL(dp), INTENT(IN), OPTIONAL                     :: laplacian(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: vlaplacian(:, :)

      INTEGER                                            :: bounds(2, 3), np, nspin, spin
      INTEGER, ALLOCATABLE                               :: floor_rows(:), keys(:, :)
      LOGICAL                                            :: have_kinetic
      REAL(dp)                                           :: energy, jump_sign
      REAL(dp), ALLOCATABLE                              :: drho(:, :, :, :), laplace(:, :, :), &
                                                            rho(:, :, :), tau(:, :, :), &
                                                            v_laplace(:, :, :), weights(:, :)
      REAL(dp), POINTER                                  :: derivative(:, :, :), vtau(:, :, :), &
                                                            vxc(:, :, :), vxg(:, :, :, :)
      TYPE(section_vals_type), POINTER                   :: functional
      TYPE(xc_derivative_set_type)                       :: derivatives
      TYPE(xc_derivative_type), POINTER                  :: energy_term
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: fields

      np = SIZE(density, 1)
      nspin = SIZE(density, 2)
      CPASSERT((nspin == 1 .AND. .NOT. lsd) .OR. (nspin == 2 .AND. lsd))
      functional => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      needs = xc_functionals_get_needs(functional, lsd=lsd, calc_potential=.TRUE.)
      have_kinetic = PRESENT(kinetic_density)
      IF (PRESENT(kinetic_available)) have_kinetic = have_kinetic .AND. kinetic_available
      IF ((needs%tau .OR. needs%tau_spin) .AND. .NOT. have_kinetic) THEN
         CPABORT("Missing independent valence or core kinetic density for inverse XC")
      END IF
      IF (needs%laplace_rho .OR. needs%laplace_rho_spin) THEN
         IF (.NOT. PRESENT(laplacian)) THEN
            CPABORT("Missing density Laplacian for inverse mixed XC")
         END IF
         CPASSERT(PRESENT(vlaplacian))
         CPASSERT(ALL(SHAPE(laplacian) == [np, nspin]))
         CPASSERT(ALL(SHAPE(vlaplacian) == [np, nspin]))
         ALLOCATE (laplace(np, 1, nspin), v_laplace(np, 1, nspin))
         laplace(:, 1, :) = laplacian
      END IF
      energy_density = 0.0_dp
      vdensity = 0.0_dp
      vgradient = 0.0_dp
      IF (PRESENT(vkinetic)) vkinetic = 0.0_dp
      IF (PRESENT(vlaplacian)) vlaplacian = 0.0_dp
      IF (PRESENT(kinetic_density)) THEN
         CPASSERT(ALL(SHAPE(kinetic_density) == [np, nspin]))
      END IF
      IF (PRESENT(vkinetic)) THEN
         CPASSERT(ALL(SHAPE(vkinetic) == [np, nspin]))
      END IF
      IF (np == 0) RETURN
      bounds(1, :) = 1
      bounds(2, :) = [np, 1, 1]
      ALLOCATE (rho(np, 1, nspin), drho(4, np, 1, nspin), tau(np, 1, nspin), weights(np, 1))
      ALLOCATE (vxc(np, 1, nspin), vxg(3, np, 1, nspin), vtau(np, 1, nspin))
      NULLIFY (derivative)
      rho(:, 1, :) = density
      tau = 0.0_dp
      IF (have_kinetic) tau(:, 1, :) = kinetic_density
      weights = 1.0_dp
      vxc = 0.0_dp
      vxg = 0.0_dp
      vtau = 0.0_dp
      DO spin = 1, nspin
         drho(1:3, :, 1, spin) = TRANSPOSE(gradient(:, :, spin))
         drho(4, :, 1, spin) = SQRT(SUM(gradient(:, :, spin)**2, DIM=2))
      END DO
      CALL xc_rho_set_create(fields, bounds, rho_cutoff=section_get_rval(xc_section, "DENSITY_CUTOFF"), &
                             drho_cutoff=section_get_rval(xc_section, "GRADIENT_CUTOFF"), &
                             tau_cutoff=section_get_rval(xc_section, "TAU_CUTOFF"))
      CALL xc_rho_set_atom_update(fields, needs, nspin, bounds)
      CALL fill_rho_set(fields, lsd, nspin, needs, rho, drho, tau, np, 1, laplacian=laplace)
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints)) THEN
            IF (skala_density_constraints_count(density_constraints, domain) > 0) THEN
               CPASSERT(PRESENT(atom_grid))
               CPASSERT(SIZE(atom_grid%atoms) == np)
               CPASSERT(SIZE(atom_grid%atom_rows) == np)
               ALLOCATE (keys(3, np))
               keys(1, :) = atom_grid%atoms
               keys(2, :) = atom_grid%atom_rows
               keys(3, :) = 1
               CALL xc_functionals_select_floor_limits(functional, density_constraints, fields, nspin, domain, &
                                                       keys, selected_rows=floor_rows)
            END IF
         END IF
      END IF
      CALL xc_dset_create(derivatives, local_bounds=bounds)
      CALL vxc_of_r_new(functional, fields, derivatives, 1, needs, weights, lsd, np, 1, energy, vxc, vxg, vtau, &
                        vlaplacian=v_laplace)
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints) .AND. ALLOCATED(floor_rows)) THEN
            IF (skala_density_jumps_active(density_constraints)) THEN
               CPASSERT(PRESENT(atom_grid))
               jump_sign = 1.0_dp
               IF (domain == skala_background_domain) jump_sign = -1.0_dp
               IF (domain == skala_background_domain .AND. ALLOCATED(atom_grid%background_weights)) THEN
                  CALL xc_functionals_collect_floor_jumps(functional, density_constraints, fields, derivatives, &
                                                   floor_rows, domain, jump_sign, RESHAPE(atom_grid%background_weights, [np, 1, 1]))
               ELSE
                  CALL xc_functionals_collect_floor_jumps(functional, density_constraints, fields, derivatives, &
                                                          floor_rows, domain, jump_sign, RESHAPE(atom_grid%weights, [np, 1, 1]))
               END IF
            END IF
         END IF
      END IF
      energy_term => xc_dset_get_derivative(derivatives, [INTEGER::])
      IF (ASSOCIATED(energy_term)) THEN
         CALL xc_derivative_get(energy_term, deriv_data=derivative)
         energy_density = derivative(:, 1, 1)
      END IF
      vdensity = vxc(:, 1, :)
      IF (ALLOCATED(v_laplace)) vlaplacian(:, :) = v_laplace(:, 1, :)
      IF (PRESENT(vkinetic)) vkinetic(:, :) = vtau(:, 1, :)
      DO spin = 1, nspin
         vgradient(:, :, spin) = TRANSPOSE(vxg(:, :, 1, spin))
      END DO
      CALL xc_dset_release(derivatives)
      CALL xc_rho_set_release(fields)
      DEALLOCATE (vxc, vxg, vtau)
   END SUBROUTINE evaluate_xc_fields

! **************************************************************************************************
!> \brief Evaluate the inverse XC residual against interpolated native PW descriptors.
!> \param frames ...
!> \param augmentation ...
!> \param matrices ...
!> \param kweights ...
!> \param points ...
!> \param weights ...
!> \param fields Replicated native XC density and physical Cartesian gradient including frozen core.
!>               Descriptors per spin are (density,gx,gy,gz), with tau last when kinetic is supplied.
!> \param grid Native source grid.
!> \param cell Native source periodicity.
!> \param core_density ...
!> \param core_gradient ...
!> \param xc_section ...
!> \param lsd ...
!> \param comm Point-batch communicator.
!> \param state ...
!> \param energy ...
!> \param grid_adjoint Globally reduced negative background descriptor transpose including atom weights.
!>                     Fold gradient covectors with the native spectral transpose and divide by the
!>                     PW volume element before integrating an unweighted scalar potential.
!>                     Unallocated for energy-only evaluation or descriptor sampling.
!> \param kinetic Optional independent kind-indexed valence kinetic kernels.
!> \param core_tau Prescribed exact frozen-core kinetic density when kinetic is supplied.
!> \param atom_grid Complete local atom blocks for nonlocal Skala evaluation.
!> \param paw_reconstruction Optional PAW-only reconstruction caches for the composite fields.
!> \param density_constraints Owned selected derivatives, invalidated by geometry or atomic-layout changes.
!> \param just_energy Evaluate the original energy without AO or background derivative assembly.
!> \param orbital_factors Optional original MO factors certified by the caller for this density.
!> \param core_laplacian Optional core density Laplacian in the exact field.
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_grid_evaluate(frames, augmentation, matrices, kweights, points, weights, &
                                              fields, grid, cell, core_density, core_gradient, xc_section, &
                                              lsd, comm, state, energy, grid_adjoint, kinetic, core_tau, atom_grid, &
                                              paw_reconstruction, density_constraints, just_energy, orbital_factors, &
                                              core_laplacian, &
                                              skala_state)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), weights(:), &
                                                            fields(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN)                               :: core_density(:, :), &
                                                            core_gradient(:, :, :)
      TYPE(section_vals_type), POINTER                   :: xc_section
      LOGICAL, INTENT(IN)                                :: lsd
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_xc_type), INTENT(OUT)          :: state
      REAL(dp), INTENT(OUT)                              :: energy
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: grid_adjoint(:, :, :, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: core_tau(:, :)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN), &
         OPTIONAL                                        :: atom_grid
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      TYPE(skala_density_constraints_type), OPTIONAL, &
         POINTER                                         :: density_constraints
      LOGICAL, INTENT(IN), OPTIONAL                      :: just_energy
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_factors
      REAL(dp), INTENT(IN), OPTIONAL                     :: core_laplacian(:, :)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      INTEGER                                            :: atom, axis, np, ns, spin, stride
      INTEGER, ALLOCATABLE                               :: atomic_sizes(:)
      REAL(dp), ALLOCATABLE                              :: background(:, :), gradient(:, :, :), &
                                                            laplacian(:, :), tau(:, :), &
                                                            values(:, :)
      TYPE(skala_density_constraints_type), POINTER      :: selected_constraints

      np = SIZE(points, 2)
      ns = SIZE(matrices, 4)
      NULLIFY (selected_constraints)
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints)) THEN
            IF (skala_density_constraints_count(density_constraints, skala_atom_domain) + &
                skala_density_constraints_count(density_constraints, skala_background_domain) > 0) THEN
               CPASSERT(PRESENT(atom_grid))
               ALLOCATE (atomic_sizes(SIZE(frames(1)%frame%positions, 2)))
               DO atom = 1, SIZE(atomic_sizes)
                  atomic_sizes(atom) = COUNT(atom_grid%atoms == atom)
               END DO
               CALL comm%sum(atomic_sizes)
               IF (skala_density_constraints_matches(density_constraints, ns, grid%npts, grid%bounds, &
                                                     cell%hmat, frames(1)%frame%positions, atomic_sizes)) THEN
                  selected_constraints => density_constraints
               END IF
            END IF
         END IF
      END IF
      CPASSERT(PRESENT(kinetic) .EQV. PRESENT(core_tau))
      stride = 4
      IF (PRESENT(kinetic)) stride = 5
      IF (PRESENT(core_laplacian)) stride = stride + 1
      CPASSERT(SIZE(fields, 4) == stride*ns)
      ALLOCATE (values(np, stride*ns), background(np, ns), gradient(np, 3, ns))
      IF (PRESENT(kinetic)) ALLOCATE (tau(np, ns))
      IF (PRESENT(core_laplacian)) ALLOCATE (laplacian(np, ns))
      CALL interpolate_native_grid_batch(fields, grid, cell, points, values, wrap_auxiliary_cell=.TRUE., continuous=.TRUE.)
      DO spin = 1, ns
         background(:, spin) = values(:, stride*(spin - 1) + 1)
         DO axis = 1, 3
            gradient(:, axis, spin) = values(:, stride*(spin - 1) + 1 + axis)
         END DO
         IF (PRESENT(kinetic)) tau(:, spin) = values(:, stride*(spin - 1) + 5)
         IF (PRESENT(core_laplacian)) laplacian(:, spin) = values(:, stride*spin)
      END DO
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints)) THEN
            IF (skala_density_samples_only(density_constraints)) selected_constraints => density_constraints
         END IF
      END IF
      CALL qs_upf_inverse_xc_evaluate(frames, augmentation, matrices, kweights, points, weights, &
                                      background, gradient, core_density, core_gradient, xc_section, &
                                      lsd, comm, state, energy, kinetic, tau, core_tau, atom_grid, paw_reconstruction, &
                                      selected_constraints, just_energy, orbital_factors, laplacian, core_laplacian, &
                                      skala_state=skala_state)
      IF (PRESENT(density_constraints)) THEN
         IF (ASSOCIATED(density_constraints)) THEN
            IF (skala_density_samples_active(density_constraints)) THEN
               IF (PRESENT(atom_grid)) THEN
                  IF (state%kinetic) THEN
                     CALL record_atom_descriptors(density_constraints, atom_grid, state, background, tau)
                  ELSE
                     CALL record_atom_descriptors(density_constraints, atom_grid, state, background)
                  END IF
               END IF
               IF (skala_density_samples_only(density_constraints)) RETURN
            END IF
         END IF
      END IF
      IF (PRESENT(just_energy)) THEN
         IF (just_energy) RETURN
      END IF
      CALL xc_grid_adjoint(state, points, weights, fields, grid, cell, comm, grid_adjoint)
   END SUBROUTINE qs_upf_inverse_xc_grid_evaluate

! **************************************************************************************************
!> \brief Fixed-geometry Skala response of the atomic residual and its native-grid interpolation.
!>        Both field maps and both adjoints use the original quadrature and partition weights.
!>        The returned grid covector is globally replicated and already contains those weights.
!>        Frozen-core fields have zero electronic response. This is not a complete KS kernel.
!> \param frames ...
!> \param augmentation ...
!> \param matrices_direction Unweighted Hermitian occupation-matrix direction, indexed (AO,AO,k,spin).
!> \param kweights Mesh weights applied once in the exact atomic field map.
!> \param points Local atomic evaluation points, including empty MPI owners.
!> \param weights Original signed integration measure.
!> \param state Exact atomic fields from the unperturbed original functional.
!> \param fields Globally assembled unperturbed native density, gradients and kinetic density.
!> \param fields_direction Matching primitive-field direction, with frozen-core contributions held fixed.
!> \param grid ...
!> \param cell ...
!> \param xc_section ...
!> \param comm ...
!> \param response Atomic model covector responses and globally reduced direct AO operators.
!> \param grid_adjoint Negative background response after the original interpolation transpose.
!>        The caller still applies the native spectral-gradient transpose and orbital-field map.
!> \param kinetic ...
!> \param atom_grid ...
!> \param paw_reconstruction ...
!> \param orbital_factors Optional certified original factors of the unperturbed density.
!> \param orbital_direction Matching original coefficient and occupation responses.
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_grid_model_response(frames, augmentation, matrices_direction, kweights, points, weights, &
                                                    state, fields, fields_direction, grid, cell, xc_section, comm, &
                                                    response, grid_adjoint, kinetic, atom_grid, paw_reconstruction, &
                                                    orbital_factors, orbital_direction, &
                                                    skala_state)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices_direction(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), weights(:)
      TYPE(qs_upf_inverse_xc_type), INTENT(IN)           :: state
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :), &
                                                            fields_direction(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_xc_type), INTENT(OUT)          :: response
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: grid_adjoint(:, :, :, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN)    :: atom_grid
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      TYPE(qs_upf_inverse_orbitals_type), INTENT(IN), &
         OPTIONAL                                        :: orbital_factors, orbital_direction
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      INTEGER                                            :: axis, np, ns, spin, stride
      REAL(dp), ALLOCATABLE :: background(:, :), background_direction(:, :), gradient(:, :, :), &
         gradient_direction(:, :, :), laplacian(:, :), laplacian_direction(:, :), tau(:, :), &
         tau_direction(:, :), values(:, :), values_direction(:, :)

      CPASSERT(state%kinetic .EQV. PRESENT(kinetic))
      CPASSERT(ALLOCATED(state%density))
      np = SIZE(points, 2)
      ns = SIZE(state%density, 2)
      CPASSERT(ns == 1 .OR. ns == 2)
      stride = 4
      IF (state%kinetic) stride = 5
      IF (ALLOCATED(state%laplacian)) stride = stride + 1
      CPASSERT(SIZE(fields, 4) == stride*ns)
      CPASSERT(ALL(SHAPE(fields_direction) == SHAPE(fields)))
      ALLOCATE (values(np, stride*ns), values_direction(np, stride*ns), background(np, ns), background_direction(np, ns), &
                gradient(np, 3, ns), gradient_direction(np, 3, ns), tau(np, ns), tau_direction(np, ns))
      IF (ALLOCATED(state%laplacian)) ALLOCATE (laplacian(np, ns), laplacian_direction(np, ns))
      CALL interpolate_native_grid_batch(fields, grid, cell, points, values, wrap_auxiliary_cell=.TRUE., continuous=.TRUE.)
      CALL interpolate_native_grid_batch(fields_direction, grid, cell, points, values_direction, &
                                         wrap_auxiliary_cell=.TRUE., continuous=.TRUE.)
      tau = 0.0_dp; tau_direction = 0.0_dp
      DO spin = 1, ns
         background(:, spin) = values(:, stride*(spin - 1) + 1)
         background_direction(:, spin) = values_direction(:, stride*(spin - 1) + 1)
         DO axis = 1, 3
            gradient(:, axis, spin) = values(:, stride*(spin - 1) + 1 + axis)
            gradient_direction(:, axis, spin) = values_direction(:, stride*(spin - 1) + 1 + axis)
         END DO
         IF (state%kinetic) THEN
            tau(:, spin) = values(:, stride*(spin - 1) + 5)
            tau_direction(:, spin) = values_direction(:, stride*(spin - 1) + 5)
         END IF
         IF (ALLOCATED(state%laplacian)) THEN
            laplacian(:, spin) = values(:, stride*spin)
            laplacian_direction(:, spin) = values_direction(:, stride*spin)
         END IF
      END DO
      CALL qs_upf_inverse_xc_model_response(frames, augmentation, matrices_direction, kweights, points, weights, &
                                            state, background, gradient, tau, background_direction, gradient_direction, &
                                            tau_direction, xc_section, comm, response, kinetic, atom_grid, paw_reconstruction, &
                                            orbital_factors, orbital_direction, laplacian, laplacian_direction, &
                                            skala_state=skala_state)
      CALL xc_grid_adjoint(response, points, weights, fields, grid, cell, comm, grid_adjoint)
   END SUBROUTINE qs_upf_inverse_xc_grid_model_response

! **************************************************************************************************
!> \brief Shared original transpose for first atomic covectors and their fixed-geometry responses.
!>        Native Skala covectors already carry the signed quadrature. Semilocal covectors do not.
!> \param state Atomic background covectors with their original weighting convention.
!> \param points Local atomic evaluation points.
!> \param weights Original signed integration measure.
!> \param fields Native-grid fields defining the output shape.
!> \param grid ...
!> \param cell ...
!> \param comm ...
!> \param grid_adjoint Globally replicated native-grid covector.
! **************************************************************************************************
   SUBROUTINE xc_grid_adjoint(state, points, weights, fields, grid, cell, comm, grid_adjoint)
      TYPE(qs_upf_inverse_xc_type), INTENT(IN)           :: state
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:), &
                                                            fields(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: grid_adjoint(:, :, :, :)

      INTEGER                                            :: axis, np, ns, spin, stride
      REAL(dp), ALLOCATABLE                              :: covectors(:, :), integration_weights(:)

      np = SIZE(points, 2)
      CPASSERT(SIZE(weights) == np)
      CPASSERT(ALLOCATED(state%background_vdensity))
      ns = SIZE(state%background_vdensity, 2)
      stride = 4
      IF (state%kinetic) stride = 5
      IF (ALLOCATED(state%laplacian)) stride = stride + 1
      CPASSERT(SIZE(fields, 4) == stride*ns)
      ALLOCATE (integration_weights(np), covectors(np, stride*ns))
      integration_weights(:) = weights
      IF (ALLOCATED(state%background_weights)) integration_weights(:) = state%background_weights
      IF (state%weighted_adjoint) integration_weights = 1.0_dp
      DO spin = 1, ns
         covectors(:, stride*(spin - 1) + 1) = integration_weights*state%background_vdensity(:, spin)
         DO axis = 1, 3
            covectors(:, stride*(spin - 1) + 1 + axis) = integration_weights*state%background_vgradient(:, axis, spin)
         END DO
         IF (state%kinetic) covectors(:, stride*(spin - 1) + 5) = integration_weights*state%background_vtau(:, spin)
         IF (ALLOCATED(state%laplacian)) covectors(:, stride*spin) = integration_weights*state%background_vlaplacian(:, spin)
      END DO
      ALLOCATE (grid_adjoint, MOLD=fields)
      grid_adjoint = 0.0_dp
      CALL native_grid_batch_adjoint(covectors, grid, cell, points, grid_adjoint, wrap_auxiliary_cell=.TRUE., continuous=.TRUE.)
      CALL comm%sum(grid_adjoint)
   END SUBROUTINE xc_grid_adjoint

! **************************************************************************************************
!> \brief Retain the physical inputs of the exact and background atomic Skala evaluations.
!>        Recording uses the KS owner even when no subgradient has been selected yet.
!>        Core terms, original augmentation and paired-spin scaling are unchanged.
!> \param constraints ...
!> \param atom_grid ...
!> \param state ...
!> \param background_density ...
!> \param background_tau Optional kinetic inputs, present when the functional requests them.
! **************************************************************************************************
   SUBROUTINE record_atom_descriptors(constraints, atom_grid, state, background_density, background_tau)
      TYPE(skala_density_constraints_type), &
         INTENT(INOUT)                                   :: constraints
      TYPE(qs_upf_inverse_atom_grid_type), INTENT(IN)    :: atom_grid
      TYPE(qs_upf_inverse_xc_type), INTENT(IN)           :: state
      REAL(dp), INTENT(IN)                               :: background_density(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: background_tau(:, :)

      INTEGER, ALLOCATABLE                               :: indices(:, :)
      REAL(dp)                                           :: scale

      ALLOCATE (indices(3, SIZE(atom_grid%atoms)))
      indices(1, :) = atom_grid%atoms
      indices(2, :) = atom_grid%atom_rows
      indices(3, :) = 1
      scale = 1.0_dp
      IF (SIZE(state%density, 2) == 1) scale = 0.5_dp
      IF (state%kinetic) THEN
         CPASSERT(PRESENT(background_tau))
         CALL skala_density_samples_put(constraints, skala_atom_domain, indices, &
                                        scale*state%density, scale*state%tau)
         CALL skala_density_samples_put(constraints, skala_background_domain, indices, &
                                        scale*background_density, scale*background_tau)
      ELSE
         CALL skala_density_samples_put(constraints, skala_atom_domain, indices, scale*state%density)
         CALL skala_density_samples_put(constraints, skala_background_domain, indices, scale*background_density)
      END IF
   END SUBROUTINE record_atom_descriptors

! **************************************************************************************************
!> \brief Joint inverse XC response including native source-field and interpolation geometry.
!> \param frames ...
!> \param augmentation ...
!> \param matrices ...
!> \param kweights ...
!> \param points ...
!> \param weights ...
!> \param state ...
!> \param fields ...
!> \param fields_response Native source descriptor response at fixed grid indices, absent if zero.
!> \param grid ...
!> \param cell ...
!> \param point_response ...
!> \param weights_response ...
!> \param atom_response ...
!> \param cell_response Response of the common physical cell and auxiliary PW lattice.
!> \param reduced_k_response ...
!> \param coefficients_response ...
!> \param core_response ...
!> \param core_gradient_response ...
!> \param comm ...
!> \param response ...
!> \param kinetic Same optional valence kinetic kernels as in the unperturbed evaluation.
!> \param core_tau_response Prescribed frozen-core kinetic-density response.
!> \param paw_reconstruction Same optional PAW-only reconstruction caches as in the evaluation.
!> \param background_weights_response ...
!> \param core_laplacian_response Optional geometry derivative of the exact core density Laplacian.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_grid_response(frames, augmentation, matrices, kweights, points, weights, state, &
                                              fields, fields_response, grid, cell, point_response, weights_response, &
                                              atom_response, cell_response, reduced_k_response, coefficients_response, &
                                              core_response, core_gradient_response, comm, response, kinetic, core_tau_response, &
                                              paw_reconstruction, background_weights_response, core_laplacian_response)
      TYPE(qs_upf_inverse_frame_ref_type), INTENT(IN)    :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), INTENT(IN) :: augmentation
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :, :)
      REAL(dp), INTENT(IN)                               :: kweights(:), points(:, :), weights(:)
      TYPE(qs_upf_inverse_xc_type), INTENT(IN)           :: state
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: fields_response(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN) :: point_response(:, :), weights_response(:), atom_response(:, :), &
         cell_response(3, 3), reduced_k_response(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coefficients_response(:, :, :)
      REAL(dp), INTENT(IN) :: core_response(:, :), core_gradient_response(:, :, :)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      REAL(dp), INTENT(OUT)                              :: response
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: core_tau_response(:, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: paw_reconstruction(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: background_weights_response(:), &
                                                            core_laplacian_response(:, :)

      INTEGER                                            :: axis, np, ns, spin, stride
      REAL(dp)                                           :: lattice_error, lattice_tolerance
      REAL(dp), ALLOCATABLE                              :: background(:, :), gradient(:, :, :), &
                                                            laplacian(:, :), tau(:, :), &
                                                            values(:, :)

      np = SIZE(points, 2)
      ns = SIZE(matrices, 4)
      CPASSERT(state%kinetic .EQV. PRESENT(kinetic))
      CPASSERT(state%kinetic .EQV. PRESENT(core_tau_response))
      stride = 4
      IF (state%kinetic) stride = 5
      CPASSERT(ALLOCATED(state%laplacian) .EQV. PRESENT(core_laplacian_response))
      IF (ALLOCATED(state%laplacian)) stride = stride + 1
      CPASSERT(SIZE(fields, 4) == stride*ns)
      ! The auxiliary Fourier fields wrap in every direction, also for isolated electrostatics.
      ! Their interpolation response uses the same lattice as the physical integration points.
      lattice_error = MAXVAL(ABS(grid%dh*SPREAD(REAL(grid%npts, dp), 1, 3) - cell%hmat))
      lattice_tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(cell%hmat)))
      CPASSERT(lattice_error < lattice_tolerance)
      ALLOCATE (values(np, stride*ns), background(np, ns), gradient(np, 3, ns))
      IF (state%kinetic) ALLOCATE (tau(np, ns))
      IF (ALLOCATED(state%laplacian)) ALLOCATE (laplacian(np, ns))
      CALL native_grid_batch_response(fields, fields_response, grid, cell, points, &
                                      point_response, cell_response, values, wrap_auxiliary_cell=.TRUE., continuous=.TRUE.)
      DO spin = 1, ns
         background(:, spin) = values(:, stride*(spin - 1) + 1)
         DO axis = 1, 3
            gradient(:, axis, spin) = values(:, stride*(spin - 1) + 1 + axis)
         END DO
         IF (state%kinetic) tau(:, spin) = values(:, stride*(spin - 1) + 5)
         IF (ALLOCATED(state%laplacian)) laplacian(:, spin) = values(:, stride*spin)
      END DO
      CALL qs_upf_inverse_xc_response(frames, augmentation, matrices, kweights, points, weights, state, &
                                      point_response, weights_response, atom_response, cell_response, &
                                      reduced_k_response, coefficients_response, background, gradient, &
                                      core_response, core_gradient_response, comm, response, kinetic, tau, core_tau_response, &
                                      paw_reconstruction, background_weights_response, laplacian, core_laplacian_response)
   END SUBROUTINE qs_upf_inverse_xc_grid_response

! **************************************************************************************************
!> \brief Whether the XC gradient is defined by the grid density alone.
!> \param xc_deriv_id Selected native XC derivative.
!> \param laplacian Whether the XC functional needs the density Laplacian.
!> \return True for a grid derivative with a matching adjoint.
! **************************************************************************************************
   ELEMENTAL FUNCTION qs_upf_inverse_xc_derivative_available(xc_deriv_id, laplacian) RESULT(available)
      INTEGER, INTENT(IN)                                :: xc_deriv_id
      LOGICAL, INTENT(IN)                                :: laplacian
      LOGICAL                                            :: available

      available = xc_deriv_id /= xc_deriv_collocate .AND. (.NOT. laplacian .OR. xc_deriv_id == xc_deriv_pw)
   END FUNCTION qs_upf_inverse_xc_derivative_available

! **************************************************************************************************
!> \brief Evaluate the native Cartesian gradient of a grid density.
!> \param density Density after any XC smoothing.
!> \param density_g Matching Fourier coefficients for a reciprocal derivative.
!> \param work_g Scratch reciprocal grid for the derivative.
!> \param gradient Cartesian gradient.
!> \param deriv_id Native XC derivative selection.
! **************************************************************************************************
   SUBROUTINE grid_gradient(density, density_g, work_g, gradient, deriv_id)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: density
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: density_g
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: work_g
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: gradient(3)
      INTEGER, INTENT(IN)                                :: deriv_id

      INTEGER                                            :: axis

      DO axis = 1, 3
         IF (.NOT. xc_requires_tmp_g(deriv_id)) gradient(axis)%array = 0.0_dp
         CALL xc_pw_derive(density, work_g, gradient(axis), axis, deriv_id, pw_g=density_g)
      END DO
      IF (deriv_id /= xc_deriv_pw) CALL pw_spline_scale_deriv(gradient)
   END SUBROUTINE grid_gradient

! **************************************************************************************************
!> \brief Add the transpose of the same Cartesian gradient to a scalar covector.
!> \param gradient Cartesian covector, overwritten by the transpose coordinate map.
!> \param work_g Scratch reciprocal grid.
!> \param work_r Scratch real grid.
!> \param potential Accumulated scalar covector before transpose density smoothing.
!> \param deriv_id Native XC derivative selection.
! **************************************************************************************************
   SUBROUTINE add_grid_gradient_adjoint(gradient, work_g, work_r, potential, deriv_id)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: gradient(3)
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: work_g
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: work_r, potential
      INTEGER, INTENT(IN)                                :: deriv_id

      INTEGER                                            :: axis

      IF (deriv_id /= xc_deriv_pw) CALL pw_spline_scale_deriv(gradient, transpose=.TRUE.)
      ! Each periodic derivative in grid coordinates is skew-adjoint.
      DO axis = 1, 3
         IF (.NOT. xc_requires_tmp_g(deriv_id)) work_r%array = 0.0_dp
         CALL xc_pw_derive(gradient(axis), work_g, work_r, axis, deriv_id)
         potential%array = potential%array - work_r%array
      END DO
   END SUBROUTINE add_grid_gradient_adjoint

! **************************************************************************************************
!> \brief Replicate the native density and its Cartesian grid gradient for mixed XC.
!> \param density Native spin densities, including any prescribed frozen core.
!> \param fields Replicated descriptors, ordered as density,gx,gy,gz and optional tau per spin.
!> \param kinetic Optional matching native kinetic densities, including prescribed core.
!> \param xc_smooth_id Optional native smoothing of the density before taking its gradient.
!> \param laplacian Append the spectral density Laplacian to each spin block.
!> \param xc_deriv_id Native gradient selection, with PW as the default.
!> \param include_gradient Compute the Cartesian gradient, default true. Otherwise its slots are zero.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_pw_fields(density, fields, kinetic, xc_smooth_id, laplacian, xc_deriv_id, include_gradient)
      TYPE(pw_r3d_rs_type), INTENT(IN), TARGET           :: density(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: fields(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_smooth_id
      LOGICAL, INTENT(IN), OPTIONAL                      :: laplacian
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_deriv_id
      LOGICAL, INTENT(IN), OPTIONAL                      :: include_gradient

      INTEGER                                            :: axis, bounds(2, 3), deriv_id, smooth_id, &
                                                            spin, stride
      LOGICAL                                            :: need_spectrum, with_gradient, &
                                                            with_laplacian
      TYPE(pw_c1d_gs_type)                               :: density_g, derivative_g
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: gradient(3)
      TYPE(pw_r3d_rs_type), POINTER                      :: source
      TYPE(pw_r3d_rs_type), TARGET                       :: work_r

      deriv_id = xc_deriv_pw
      IF (PRESENT(xc_deriv_id)) deriv_id = xc_deriv_id
      smooth_id = xc_rho_no_smooth
      IF (PRESENT(xc_smooth_id)) smooth_id = xc_smooth_id
      CPASSERT(SIZE(density) > 0)
      grid => density(1)%pw_grid
      CPASSERT(ASSOCIATED(grid))
      stride = 4
      IF (PRESENT(kinetic)) THEN
         CPASSERT(SIZE(kinetic) == SIZE(density))
         stride = 5
      END IF
      with_laplacian = .FALSE.
      IF (PRESENT(laplacian)) with_laplacian = laplacian
      IF (with_laplacian) stride = stride + 1
      with_gradient = .TRUE.
      IF (PRESENT(include_gradient)) with_gradient = include_gradient
      CPASSERT(qs_upf_inverse_xc_derivative_available(deriv_id, with_laplacian))
      need_spectrum = with_laplacian .OR. (with_gradient .AND. xc_requires_tmp_g(deriv_id))
      bounds = grid%bounds_local - SPREAD(grid%bounds(1, :) - 1, 1, 2)
      ALLOCATE (fields(grid%npts(1), grid%npts(2), grid%npts(3), stride*SIZE(density)))
      fields = 0.0_dp
      IF (need_spectrum) CALL density_g%create(grid)
      IF (with_gradient .OR. with_laplacian) CALL derivative_g%create(grid)
      IF (smooth_id /= xc_rho_no_smooth .OR. with_laplacian) CALL work_r%create(grid)
      IF (with_gradient) THEN
         DO axis = 1, 3
            CALL gradient(axis)%create(grid)
         END DO
      END IF
      DO spin = 1, SIZE(density)
         CPASSERT(ASSOCIATED(density(spin)%pw_grid, grid))
         source => density(spin)
         IF (smooth_id /= xc_rho_no_smooth) THEN
            CALL xc_pw_smooth(density(spin), work_r, smooth_id)
            source => work_r
         END IF
         fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 1) = source%array
         IF (PRESENT(kinetic)) THEN
            CPASSERT(ASSOCIATED(kinetic(spin)%pw_grid, grid))
            fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                   bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 5) = kinetic(spin)%array
         END IF
         IF (need_spectrum) CALL pw_transfer(source, density_g)
         IF (with_gradient) THEN
            CALL grid_gradient(source, density_g, derivative_g, gradient, deriv_id)
            DO axis = 1, 3
               fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                      bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 1 + axis) = gradient(axis)%array
            END DO
         END IF
         IF (with_laplacian) THEN
            derivative_g%array(:) = density_g%array
            CALL pw_laplace(derivative_g)
            CALL pw_transfer(derivative_g, work_r)
            fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                   bounds(1, 3):bounds(2, 3), stride*spin) = work_r%array
         END IF
      END DO
      IF (grid%para%mode /= PW_MODE_LOCAL) CALL grid%para%group%sum(fields)
      IF (need_spectrum) CALL density_g%release()
      IF (with_gradient .OR. with_laplacian) CALL derivative_g%release()
      IF (smooth_id /= xc_rho_no_smooth .OR. with_laplacian) CALL work_r%release()
      IF (with_gradient) THEN
         DO axis = 1, 3
            CALL gradient(axis)%release()
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_xc_pw_fields

! **************************************************************************************************
!> \brief Fold weighted density/gradient covectors into the native unweighted scalar potential.
!> \param fields Globally assembled Euclidean covectors from the atomic interpolation transpose.
!> \param potential Created native spin potentials, with the same grid as the source density.
!>                  Contains (lambda_n - div(lambda_g) + Laplacian(lambda_L))/dvol with transpose smoothing.
!> \param kinetic_potential Optional created native kinetic potentials, receiving lambda_tau/dvol.
!> \param xc_smooth_id Optional transpose of the same native density smoothing.
!> \param laplacian Whether to fold in the Laplacian covector in each spin block.
!> \param xc_deriv_id The same native gradient selection as in the forward map.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_pw_adjoint(fields, potential, kinetic_potential, xc_smooth_id, laplacian, xc_deriv_id)
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: potential(:)
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: kinetic_potential(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_smooth_id
      LOGICAL, INTENT(IN), OPTIONAL                      :: laplacian
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_deriv_id

      INTEGER                                            :: axis, bounds(2, 3), deriv_id, smooth_id, &
                                                            spin, stride
      LOGICAL                                            :: with_laplacian
      TYPE(pw_c1d_gs_type)                               :: derivative_g
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: derivative_r, gradient(3), work_r

      deriv_id = xc_deriv_pw
      IF (PRESENT(xc_deriv_id)) deriv_id = xc_deriv_id
      smooth_id = xc_rho_no_smooth
      IF (PRESENT(xc_smooth_id)) smooth_id = xc_smooth_id
      CPASSERT(SIZE(potential) > 0)
      grid => potential(1)%pw_grid
      CPASSERT(ASSOCIATED(grid))
      stride = 4
      IF (PRESENT(kinetic_potential)) THEN
         CPASSERT(SIZE(kinetic_potential) == SIZE(potential))
         stride = 5
      END IF
      with_laplacian = .FALSE.
      IF (PRESENT(laplacian)) with_laplacian = laplacian
      IF (with_laplacian) stride = stride + 1
      CPASSERT(qs_upf_inverse_xc_derivative_available(deriv_id, with_laplacian))
      CPASSERT(ALL(SHAPE(fields) == [grid%npts, stride*SIZE(potential)]))
      CPASSERT(grid%dvol > 0.0_dp)
      bounds = grid%bounds_local - SPREAD(grid%bounds(1, :) - 1, 1, 2)
      CALL derivative_g%create(grid)
      CALL work_r%create(grid)
      CALL derivative_r%create(grid)
      DO axis = 1, 3
         CALL gradient(axis)%create(grid)
      END DO
      DO spin = 1, SIZE(potential)
         CPASSERT(ASSOCIATED(potential(spin)%pw_grid, grid))
         potential(spin)%array(:, :, :) = fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                                                 bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 1)
         IF (PRESENT(kinetic_potential)) THEN
            CPASSERT(ASSOCIATED(kinetic_potential(spin)%pw_grid, grid))
            kinetic_potential(spin)%array(:, :, :) = fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                                                            bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 5)/grid%dvol
         END IF
         DO axis = 1, 3
            gradient(axis)%array = fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                                          bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 1 + axis)
         END DO
         CALL add_grid_gradient_adjoint(gradient, derivative_g, derivative_r, potential(spin), deriv_id)
         IF (with_laplacian) THEN
            work_r%array(:, :, :) = fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                                           bounds(1, 3):bounds(2, 3), stride*spin)
            CALL pw_transfer(work_r, derivative_g)
            CALL pw_laplace(derivative_g)
            CALL pw_transfer(derivative_g, derivative_r)
            potential(spin)%array(:, :, :) = potential(spin)%array + derivative_r%array
         END IF
         IF (smooth_id /= xc_rho_no_smooth) THEN
            ! The native periodic smoothing stencil is symmetric.
            CALL xc_pw_smooth(potential(spin), work_r, smooth_id)
            potential(spin)%array(:, :, :) = work_r%array
         END IF
         potential(spin)%array(:, :, :) = potential(spin)%array/grid%dvol
      END DO
      CALL derivative_g%release()
      CALL work_r%release()
      CALL derivative_r%release()
      DO axis = 1, 3
         CALL gradient(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_xc_pw_adjoint

! **************************************************************************************************
!> \brief Response of native source descriptors at fixed grid topology and reciprocal indices.
!> \param density_response Spin-density response at fixed native real-grid indices, including core.
!> \param fields Current descriptors from qs_upf_inverse_xc_pw_fields.
!> \param lattice_response Response of the PW lattice, dh(:,axis)*npts(axis).
!> \param fields_response Replicated density and gradient response, including the Cartesian frame change.
!> \param kinetic_response Optional complete kinetic-density response at fixed native grid indices.
!> \param xc_smooth_id Optional native smoothing with fixed stencil weights on the grid indices.
!> \param laplacian Append the density Laplacian response to each spin block.
!> \param xc_deriv_id Native gradient selection on the fixed grid topology.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_pw_response(density_response, fields, lattice_response, fields_response, &
                                            kinetic_response, xc_smooth_id, laplacian, xc_deriv_id)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: density_response(:)
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :), &
                                                            lattice_response(3, 3)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: fields_response(:, :, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic_response(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_smooth_id
      LOGICAL, INTENT(IN), OPTIONAL                      :: laplacian
      INTEGER, INTENT(IN), OPTIONAL                      :: xc_deriv_id

      REAL(dp)                                           :: lattice_inverse(3, 3), strain(3, 3)
      TYPE(pw_grid_type), POINTER                        :: grid

      CALL qs_upf_inverse_xc_pw_fields(density_response, fields_response, kinetic_response, xc_smooth_id, &
                                       laplacian, xc_deriv_id)
      CPASSERT(ALL(SHAPE(fields) == SHAPE(fields_response)))
      grid => density_response(1)%pw_grid
      lattice_inverse = grid%dh_inv/SPREAD(REAL(grid%npts, dp), 2, 3)
      strain = MATMUL(lattice_response, lattice_inverse)
      CALL qs_upf_inverse_xc_pw_geometry(fields, grid, strain, SIZE(density_response), fields_response, laplacian)
   END SUBROUTINE qs_upf_inverse_xc_pw_response

! **************************************************************************************************
!> \brief Add the explicit reciprocal-vector response at fixed density samples and grid indices.
!> \param fields Current Fourier-grid descriptors with spin blocks.
!> \param grid Native Fourier grid.
!> \param strain Cartesian deformation gradient increment.
!> \param nspin Number of spin blocks.
!> \param fields_response Accumulated response of the descriptor fields.
!> \param laplacian Whether the final component of each spin block is the density Laplacian.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_pw_geometry(fields, grid, strain, nspin, fields_response, laplacian)
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: grid
      REAL(dp), INTENT(IN)                               :: strain(3, 3)
      INTEGER, INTENT(IN)                                :: nspin
      REAL(dp), INTENT(INOUT)                            :: fields_response(:, :, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: laplacian

      INTEGER                                            :: axis, bounds(2, 3), ig, offset, other, &
                                                            spin, stride
      REAL(dp), ALLOCATABLE                              :: multiplier(:), response(:, :, :, :)
      TYPE(pw_c1d_gs_type)                               :: work_g
      TYPE(pw_r3d_rs_type)                               :: work_r

      IF (.NOT. ANY(strain /= 0.0_dp)) RETURN
      stride = SIZE(fields, 4)/nspin
      DO spin = 1, nspin
         offset = stride*(spin - 1) + 1
         DO axis = 1, 3
            DO other = 1, 3
               IF (strain(other, axis) == 0.0_dp) CYCLE
               fields_response(:, :, :, offset + axis) = fields_response(:, :, :, offset + axis) - &
                                                         strain(other, axis)*fields(:, :, :, offset + other)
            END DO
         END DO
      END DO
      IF (.NOT. PRESENT(laplacian)) RETURN
      IF (.NOT. laplacian) RETURN

      ! G responds as -strain^T G, so the multiplier -|G|^2 changes by +2 G^T strain G.
      bounds = grid%bounds_local - SPREAD(grid%bounds(1, :) - 1, 1, 2)
      CALL work_g%create(grid)
      CALL work_r%create(grid)
      ALLOCATE (multiplier(SIZE(work_g%array)), response(grid%npts(1), grid%npts(2), grid%npts(3), nspin))
      DO ig = 1, SIZE(multiplier)
         multiplier(ig) = 2.0_dp*DOT_PRODUCT(grid%g(:, ig), MATMUL(strain, grid%g(:, ig)))
      END DO
      response = 0.0_dp
      DO spin = 1, nspin
         work_r%array = fields(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                               bounds(1, 3):bounds(2, 3), stride*(spin - 1) + 1)
         CALL pw_transfer(work_r, work_g)
         work_g%array(:) = work_g%array*multiplier
         CALL pw_transfer(work_g, work_r)
         response(bounds(1, 1):bounds(2, 1), bounds(1, 2):bounds(2, 2), &
                  bounds(1, 3):bounds(2, 3), spin) = work_r%array
      END DO
      IF (grid%para%mode /= PW_MODE_LOCAL) CALL grid%para%group%sum(response)
      DO spin = 1, nspin
         fields_response(:, :, :, stride*spin) = fields_response(:, :, :, stride*spin) + response(:, :, :, spin)
      END DO
      CALL work_g%release()
      CALL work_r%release()
   END SUBROUTINE qs_upf_inverse_xc_pw_geometry

! **************************************************************************************************
!> \brief Differentiate the semilocal grid potential through the same density filter and gradient.
!> \param xc ...
!> \param density ...
!> \param density_g ...
!> \param kinetic ...
!> \param direction ...
!> \param direction_g ...
!> \param kinetic_direction ...
!> \param weights ...
!> \param pool ...
!> \param potential ...
!> \param kinetic_potential ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_xc_grid_kernel(xc, density, density_g, kinetic, direction, direction_g, kinetic_direction, &
                                            weights, pool, potential, kinetic_potential)
      TYPE(section_vals_type), POINTER                   :: xc
      TYPE(pw_r3d_rs_type), INTENT(IN), TARGET           :: density(:)
      TYPE(pw_c1d_gs_type), INTENT(IN), TARGET           :: density_g(:)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: kinetic(:)
      TYPE(pw_r3d_rs_type), INTENT(IN), TARGET           :: direction(:)
      TYPE(pw_c1d_gs_type), INTENT(IN), TARGET           :: direction_g(:)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: kinetic_direction(:)
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type), POINTER                      :: potential(:), kinetic_potential(:)

      INTEGER                                            :: axis, deriv_id, dims(3), np, ns, &
                                                            smooth_id, spin
      LOGICAL                                            :: use_laplacian
      REAL(dp), ALLOCATABLE :: dgrad(:, :, :), dlaplace(:, :), drho(:, :), dtau(:, :), &
         grad(:, :, :), laplace(:, :), rho(:, :), tau(:, :), vg(:, :, :), vlaplace(:, :), &
         vn(:, :), vt(:, :), w(:)
      TYPE(pw_c1d_gs_type)                               :: derivative_g
      TYPE(pw_c1d_gs_type), POINTER                      :: drho_g, rho_g
      TYPE(pw_c1d_gs_type), TARGET                       :: smoothed_direction_g, smoothed_g
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: derivative_r, gradient(3)
      TYPE(pw_r3d_rs_type), POINTER                      :: source, source_direction
      TYPE(pw_r3d_rs_type), TARGET                       :: smooth_direction_r, smooth_r
      TYPE(xc_rho_cflags_type)                           :: needs

      deriv_id = section_get_ival(xc, "XC_GRID%XC_DERIV")
      smooth_id = section_get_ival(xc, "XC_GRID%XC_SMOOTH_RHO")
      grid => density(1)%pw_grid
      np = SIZE(density(1)%array)
      ns = SIZE(density)
      needs = xc_functionals_get_needs(section_vals_get_subs_vals(xc, 'XC_FUNCTIONAL'), ns == 2, calc_potential=.TRUE.)
      use_laplacian = needs%laplace_rho .OR. needs%laplace_rho_spin
      CPASSERT(qs_upf_inverse_xc_derivative_available(deriv_id, use_laplacian))
      dims = SHAPE(density(1)%array)
      ALLOCATE (rho(np, ns), grad(np, 3, ns), tau(np, ns), drho(np, ns), dgrad(np, 3, ns), dtau(np, ns), &
                vn(np, ns), vg(np, 3, ns), vt(np, ns), w(np))
      IF (use_laplacian) ALLOCATE (laplace(np, ns), dlaplace(np, ns), vlaplace(np, ns))
      w = 1.0_dp
      IF (ASSOCIATED(weights)) THEN
         CPASSERT(pw_grid_compare(weights%pw_grid, grid))
         w(:) = RESHAPE(weights%array, [np])
      END IF
      CALL derivative_g%create(grid)
      DO axis = 1, 3
         CALL gradient(axis)%create(grid)
      END DO
      CALL derivative_r%create(grid)
      IF (smooth_id /= xc_rho_no_smooth) THEN
         CALL smooth_r%create(grid)
         CALL smooth_direction_r%create(grid)
         CALL smoothed_g%create(grid)
         CALL smoothed_direction_g%create(grid)
      END IF
      DO spin = 1, ns
         CPASSERT(ASSOCIATED(density(spin)%pw_grid, grid))
         CPASSERT(ASSOCIATED(direction(spin)%pw_grid, grid))
         source => density(spin)
         source_direction => direction(spin)
         rho_g => density_g(spin)
         drho_g => direction_g(spin)
         IF (smooth_id /= xc_rho_no_smooth) THEN
            CALL xc_pw_smooth(source, smooth_r, smooth_id)
            CALL xc_pw_smooth(source_direction, smooth_direction_r, smooth_id)
            source => smooth_r
            source_direction => smooth_direction_r
            IF (xc_requires_tmp_g(deriv_id)) THEN
               CALL pw_transfer(source, smoothed_g)
               CALL pw_transfer(source_direction, smoothed_direction_g)
               rho_g => smoothed_g
               drho_g => smoothed_direction_g
            END IF
         END IF
         rho(:, spin) = RESHAPE(source%array, [np])
         drho(:, spin) = RESHAPE(source_direction%array, [np])
         tau(:, spin) = RESHAPE(kinetic(spin)%array, [np])
         dtau(:, spin) = RESHAPE(kinetic_direction(spin)%array, [np])
         CALL grid_gradient(source, rho_g, derivative_g, gradient, deriv_id)
         DO axis = 1, 3
            grad(:, axis, spin) = RESHAPE(gradient(axis)%array, [np])
         END DO
         CALL grid_gradient(source_direction, drho_g, derivative_g, gradient, deriv_id)
         DO axis = 1, 3
            dgrad(:, axis, spin) = RESHAPE(gradient(axis)%array, [np])
         END DO
         IF (use_laplacian) THEN
            derivative_g%array = rho_g%array
            CALL pw_laplace(derivative_g)
            CALL pw_transfer(derivative_g, derivative_r)
            laplace(:, spin) = RESHAPE(derivative_r%array, [np])
            derivative_g%array = drho_g%array
            CALL pw_laplace(derivative_g)
            CALL pw_transfer(derivative_g, derivative_r)
            dlaplace(:, spin) = RESHAPE(derivative_r%array, [np])
         END IF
      END DO
      CALL qs_upf_inverse_xc_field_kernel(xc, rho, grad, tau, drho, dgrad, dtau, vn, vg, vt, laplace, dlaplace, vlaplace)
      ALLOCATE (potential(ns), kinetic_potential(ns))
      DO spin = 1, ns
         CALL pool%create_pw(potential(spin))
         CALL pool%create_pw(kinetic_potential(spin))
         potential(spin)%array = RESHAPE(w*vn(:, spin), dims)
         kinetic_potential(spin)%array = RESHAPE(w*vt(:, spin), dims)
         DO axis = 1, 3
            gradient(axis)%array = RESHAPE(w*vg(:, axis, spin), dims)
         END DO
         CALL add_grid_gradient_adjoint(gradient, derivative_g, derivative_r, potential(spin), deriv_id)
         IF (use_laplacian) THEN
            derivative_r%array = RESHAPE(w*vlaplace(:, spin), dims)
            CALL pw_transfer(derivative_r, derivative_g)
            CALL pw_laplace(derivative_g)
            CALL pw_transfer(derivative_g, derivative_r)
            potential(spin)%array = potential(spin)%array + derivative_r%array
         END IF
         IF (smooth_id /= xc_rho_no_smooth) THEN
            ! The native density stencils are self-adjoint on the XC grid.
            CALL xc_pw_smooth(potential(spin), derivative_r, smooth_id)
            potential(spin)%array = derivative_r%array
         END IF
      END DO
      IF (smooth_id /= xc_rho_no_smooth) THEN
         CALL smooth_r%release()
         CALL smooth_direction_r%release()
         CALL smoothed_g%release()
         CALL smoothed_direction_g%release()
      END IF
      CALL derivative_g%release()
      DO axis = 1, 3
         CALL gradient(axis)%release()
      END DO
      CALL derivative_r%release()
   END SUBROUTINE qs_upf_inverse_xc_grid_kernel

END MODULE qs_upf_inverse_xc

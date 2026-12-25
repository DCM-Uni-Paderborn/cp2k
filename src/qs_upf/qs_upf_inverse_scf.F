!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Explicit inverse-orbital attachment to native Quickstep density and operator consumers.
!>        Scalar semilocal GPW and mixed XC on full meshes with original full-wave USPP data.
! **************************************************************************************************
MODULE qs_upf_inverse_scf
   USE cell_types,                      ONLY: cell_type
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: sic_none,&
                                              uspp_method_direct,&
                                              uspp_method_inverse,&
                                              uspp_method_inverse_1c
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_matrix,&
                                              kpoint_star_operator,&
                                              kpoint_star_symmetrize_guess
   USE kpoint_transitional,             ONLY: set_1d_pointer,&
                                              set_2d_pointer
   USE kpoint_types,                    ONLY: kpoint_native_operator_clear
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE paw_types,                       ONLY: paw_potential_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_methods,                      ONLY: pw_integrate_function,&
                                              pw_scale,&
                                              pw_transfer
   USE pw_poisson_types,                ONLY: pw_poisson_analytic,&
                                              pw_poisson_mt,&
                                              pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_kpoint_density_state,         ONLY: kpoint_density_state_initialize
   USE qs_kpoint_operators,             ONLY: kpoint_operator_set_native,&
                                              kpoint_slot_ks,&
                                              kpoint_slot_s,&
                                              kpoint_slot_t
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_did_change,&
                                              qs_ks_env_type,&
                                              set_ks_env
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_set,&
                                              qs_rho_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_atomic_operators,&
                                              qs_upf_inverse_soft_projectors
   USE qs_upf_inverse_background,       ONLY: qs_upf_inverse_background_collocate,&
                                              qs_upf_inverse_background_geometry,&
                                              qs_upf_inverse_background_integrate,&
                                              qs_upf_inverse_background_operator,&
                                              qs_upf_inverse_background_prepare,&
                                              qs_upf_inverse_background_release,&
                                              qs_upf_inverse_background_set_density
   USE qs_upf_inverse_basis,            ONLY: qs_upf_inverse_basis_images,&
                                              qs_upf_inverse_basis_prepare
   USE qs_upf_inverse_core,             ONLY: qs_upf_inverse_core_collocate
   USE qs_upf_inverse_grid,             ONLY: &
        qs_upf_inverse_grid_charge_type, qs_upf_inverse_grid_collocate, &
        qs_upf_inverse_grid_integrate, qs_upf_inverse_grid_integrate_dense, &
        qs_upf_inverse_grid_metric, qs_upf_inverse_grid_metric_dense, &
        qs_upf_inverse_grid_response, qs_upf_inverse_matrix_gather, qs_upf_inverse_matrix_scatter
   USE qs_upf_inverse_gth,              ONLY: qs_upf_inverse_gth_core_init,&
                                              qs_upf_inverse_gth_core_nonlocal,&
                                              qs_upf_inverse_gth_nonlocal
   USE qs_upf_inverse_gth_local,        ONLY: qs_upf_inverse_gth_local_active,&
                                              qs_upf_inverse_gth_local_field,&
                                              qs_upf_inverse_gth_local_matrix,&
                                              qs_upf_inverse_gth_local_paw,&
                                              qs_upf_inverse_gth_local_residual
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_collocate,&
                                              qs_upf_inverse_kpoints_density,&
                                              qs_upf_inverse_kpoints_density_representative,&
                                              qs_upf_inverse_kpoints_integrate,&
                                              qs_upf_inverse_kpoints_metric,&
                                              qs_upf_inverse_kpoints_release_operators
   USE qs_upf_inverse_paw,              ONLY: qs_upf_inverse_paw_core_prepare,&
                                              qs_upf_inverse_paw_evaluate,&
                                              qs_upf_inverse_paw_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_background_type,&
                                              qs_upf_inverse_grid_type,&
                                              qs_upf_inverse_orbitals_type,&
                                              qs_upf_inverse_scf_release,&
                                              qs_upf_inverse_scf_type
   USE qs_uspp_types,                   ONLY: qs_uspp_init,&
                                              qs_uspp_release,&
                                              qs_uspp_type
   USE skala_density_constraints,       ONLY: skala_density_constraints_type,&
                                              skala_density_samples_only
   USE upf_local_integrals,             ONLY: upf_local_fourier,&
                                              upf_local_init,&
                                              upf_local_prepare_fourier
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_scf_prepare, qs_upf_inverse_scf_active
   PUBLIC :: qs_upf_inverse_scf_paw_composite
   PUBLIC :: qs_upf_inverse_scf_collocate, qs_upf_inverse_scf_integrate, qs_upf_inverse_scf_core
   PUBLIC :: qs_upf_inverse_scf_integrate_kinetic
   PUBLIC :: qs_upf_inverse_scf_initialize, qs_upf_inverse_scf_reset
   PUBLIC :: qs_upf_inverse_scf_mulliken
   PUBLIC :: qs_upf_inverse_scf_weighted_images
   PUBLIC :: qs_upf_inverse_scf_install_metric
   PUBLIC :: qs_upf_inverse_scf_paw_evaluate, qs_upf_inverse_scf_add_paw
   PUBLIC :: qs_upf_inverse_scf_add_coulomb
   PUBLIC :: qs_upf_inverse_scf_integrate_background
   PUBLIC :: qs_upf_inverse_scf_traces
   PUBLIC :: qs_upf_inverse_scf_core_response
   PUBLIC :: qs_upf_inverse_scf_response
CONTAINS

! **************************************************************************************************
!> \brief Mulliken populations from the complete physical Bloch density and charge metric.
!>        Atom permutations and AO rotations act on each density before assigning populations.
!>        Only the world source contributes to the caller's following population reduction.
!> \param ks_env Prepared original-UPF environment with accepted native Bloch densities.
!> \param populations Overwritten AO populations for each spin, before the caller's reduction.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_mulliken(ks_env, populations)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      REAL(dp), INTENT(OUT)                              :: populations(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :), representative(:, :)
      INTEGER                                            :: ik, rep, spin
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CPASSERT(ASSOCIATED(state%bloch%kpoints))
      CPASSERT(ALLOCATED(state%metric_k))
      CPASSERT(SIZE(populations, 1) == SIZE(state%metric_k, 1))
      populations = 0.0_dp
      ALLOCATE (density(state%bloch%nao, state%bloch%nao))
      DO spin = 1, SIZE(populations, 2)
         DO rep = 1, state%bloch%kpoints%nkp
            CALL qs_upf_inverse_kpoints_density_representative(state%bloch, spin, rep, representative)
            IF (.NOT. state%bloch%kpoints%para_env%is_source()) CYCLE
            DO ik = 1, SIZE(state%bloch%weights)
               IF (state%bloch%star%representative(ik) /= rep) CYCLE
               CALL kpoint_star_matrix(state%bloch%star, ik, representative, density, .FALSE.)
               populations(:, spin) = populations(:, spin) + state%bloch%weights(ik)* &
                                      SUM(REAL(density*CONJG(state%metric_k(:, :, ik)), dp), DIM=2)
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_scf_mulliken

! **************************************************************************************************
!> \brief Transform the native energy-weighted Bloch density into the ordinary image storage.
!>        Expand the same physical star used by the UPF force functional, then apply the
!>        original-coordinate image phases without changing any accepted density owner.
!> \param ks_env Prepared original-UPF environment with native W(k) already evaluated.
!> \param matrices Image-indexed energy-weighted density matrices for each spin.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_weighted_images(ks_env, matrices)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(dbcsr_p_type), INTENT(INOUT)                  :: matrices(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: weighted(:, :, :)
      INTEGER                                            :: image, spin
      TYPE(qs_upf_inverse_background_type)               :: images
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CPASSERT(ASSOCIATED(state%bloch%kpoints))
      CALL qs_upf_inverse_background_prepare(ks_env, images)
      CPASSERT(SIZE(matrices, 2) == SIZE(images%density))
      DO spin = 1, SIZE(matrices, 1)
         CALL qs_upf_inverse_kpoints_density(state%bloch, spin, weighted, energy_weighted=.TRUE.)
         CALL qs_upf_inverse_background_set_density(images, weighted)
         DO image = 1, SIZE(images%density)
            CALL dbcsr_copy(matrices(spin, image)%matrix, images%density(image)%matrix)
         END DO
      END DO
      CALL qs_upf_inverse_background_release(images)
   END SUBROUTINE qs_upf_inverse_scf_weighted_images

! **************************************************************************************************
!> \brief Explicitly install one inverse frame, its charge metric, and core operator in native KS.
!>        Never inferred from full-wave availability; caller supplies the fixed image set.
!> \param ks_env Prepared native KS environment.
!> \param grid Native physical-cell PW grid.
!> \param images Fixed physical-cell images for the Gaussian and radial fields.
!> \param info Factorization status; nonzero leaves the reference KS environment unchanged.
!> \param atom_local Optional nonoverlapping atomic inverse with native Gaussian kinetic integrals.
!> \param direct Use original projectors and soft orbitals without reconstruction.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_prepare(ks_env, grid, images, info, atom_local, direct)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      TYPE(pw_grid_type), POINTER                        :: grid
      INTEGER, INTENT(IN)                                :: images(:, :)
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct

      COMPLEX(dp), ALLOCATABLE                           :: gaussian_metric(:, :, :), &
                                                            metric_part(:, :)
      INTEGER                                            :: degree, ikind, img
      LOGICAL                                            :: do_kpoints, has_gth
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native_metric(:)
      TYPE(dbcsr_p_type), POINTER                        :: metric(:), metric_k(:, :), overlap(:), &
                                                            overlap_k(:, :)
      TYPE(dbcsr_type)                                   :: imaginary
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(pw_r3d_rs_type)                               :: one
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: previous, state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      NULLIFY (metric, metric_k, state)
      CALL get_ks_env(ks_env, upf_inverse=previous, matrix_s_kp=overlap_k, uspp=uspp, &
                      dft_control=control, do_kpoints=do_kpoints, qs_kind_set=kinds)
      CPASSERT(.NOT. ASSOCIATED(previous))
      CPASSERT(ASSOCIATED(uspp) .AND. ASSOCIATED(grid))
      IF (.NOT. (control%qs_control%gpw .OR. control%qs_control%gapw_xc .OR. control%qs_control%gapw)) THEN
         CPABORT("Unsupported inverse SCF density representation")
      END IF
      IF (control%drho_by_collocation) THEN
         CPABORT("Inverse SCF needs spectral XC gradients")
      END IF
      IF (control%do_sccs .OR. control%qs_control%cdft .OR. &
        control%qs_control%rigpw .OR. control%qs_control%lrigpw .OR. control%dft_plus_u .OR. control%sic_method_id /= sic_none) THEN
         CPABORT("Unsupported inverse SCF density consumer")
      END IF
      CALL qs_upf_inverse_basis_prepare(ks_env, grid, images, state, info, atom_local, direct)
      IF (info /= 0) RETURN
      has_gth = .FALSE.
      DO ikind = 1, SIZE(kinds)
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) has_gth = .TRUE.
      END DO
      IF (has_gth .AND. ANY(state%paw%active)) THEN
         ALLOCATE (state%gth_paw_core(SIZE(kinds)))
         degree = -1
         DO ikind = 1, SIZE(kinds)
            IF (kinds(ikind)%ghost) CYCLE
            IF (.NOT. ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
            IF (kinds(ikind)%gth_potential%nppnl == 0) CYCLE
            degree = MAX(degree, kinds(ikind)%gth_potential%lprj_ppnl_max + 1)
         END DO
         IF (degree >= 0) THEN
            DO ikind = 1, SIZE(kinds)
               IF (.NOT. state%paw(ikind)%active) CYCLE
               CALL qs_upf_inverse_gth_core_init(kinds(ikind)%sgp_potential%upf_data, degree, &
                                                 state%gth_paw_core(ikind))
               IF (.NOT. state%gth_paw_core(ikind)%available) THEN
                  CPABORT(TRIM(state%gth_paw_core(ikind)%reason))
               END IF
            END DO
         END IF
      END IF
      IF (state%native_gaussian) THEN
         CALL one%create(grid)
         one%array = 1.0_dp
         ALLOCATE (gaussian_metric, MOLD=state%gaussian_kinetic)
         CALL qs_upf_inverse_background_integrate(state%gaussian, potential=one, &
                                                  ao_operators=gaussian_metric, ks_env=ks_env)
         CALL one%release()
      END IF
      IF (do_kpoints) THEN
         CALL qs_upf_inverse_kpoints_metric(state%bloch, native_metric, dense=state%metric_k, &
                                            orbital_fields=.NOT. state%native_gaussian)
         CALL qs_upf_inverse_kpoints_release_operators(native_metric)
         IF (state%native_gaussian) state%metric_k(:, :, :) = state%metric_k + gaussian_metric
         ! The image-indexed matrix set is only the direct metric's source identity.
         ! Physical matrix values are the complete native Bloch matrices, never these zeros.
         CALL dbcsr_allocate_matrix_set(metric_k, 1, SIZE(overlap_k, 2))
         DO img = 1, SIZE(overlap_k, 2)
            ALLOCATE (metric_k(1, img)%matrix)
            CALL dbcsr_copy(metric_k(1, img)%matrix, overlap_k(1, img)%matrix)
            CALL dbcsr_set(metric_k(1, img)%matrix, 0.0_dp)
         END DO
         CALL set_2d_pointer(state%metric, metric_k)
         state%enabled = .TRUE.
         CALL set_ks_env(ks_env, upf_inverse=state)
         CALL qs_upf_inverse_core_collocate(ks_env)
         CALL register_bloch(state, metric_k, kpoint_slot_s, state%metric_k)
         CALL qs_upf_inverse_scf_core(ks_env)
         CALL kpoint_density_state_initialize(state%bloch%kpoints, control%qs_control%uspp_method)
         CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
         RETURN
      END IF
      CPASSERT(control%nimages == 1)
      CALL get_ks_env(ks_env, matrix_s=overlap)
      ALLOCATE (metric(1))
      ALLOCATE (metric(1)%matrix)
      IF (state%native_gaussian) THEN
         CALL qs_upf_inverse_grid_metric_dense(state%frame, state%frame%ao%radial_q, metric_part, orbital_fields=.FALSE.)
         metric_part(:, :) = metric_part + gaussian_metric(:, :, 1)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, metric_part, overlap(1)%matrix, metric(1)%matrix, imaginary)
      ELSE
         CALL qs_upf_inverse_grid_metric(state%frame, state%frame%ao%radial_q, overlap(1)%matrix, &
                                         metric(1)%matrix, imaginary)
      END IF
      CALL check_real(state, metric(1)%matrix, imaginary)
      CALL dbcsr_release(imaginary)
      CALL set_1d_pointer(state%metric, metric)
      ! Retain all inverse-mediated AO fill in native density/KS allocation as well as in M.
      CALL dbcsr_copy(uspp%ao_pattern, metric(1)%matrix)
      CALL dbcsr_set(uspp%ao_pattern, 0.0_dp)
      state%enabled = .TRUE.
      CALL set_ks_env(ks_env, upf_inverse=state)
      CALL qs_upf_inverse_core_collocate(ks_env)
      CALL qs_upf_inverse_scf_core(ks_env)
      CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
   END SUBROUTINE qs_upf_inverse_scf_prepare

! **************************************************************************************************
!> \brief Install the charge metric of a supplied density functional before native SCF starts.
!>        The same AO order and global k order as the defining inverse frames are required.
!>        Geometry changes must rebuild the functional, metric and allocation pattern together.
!> \param ks_env Freshly prepared inverse environment, before density or operator evaluations.
!> \param dense Hermitian per-k unit-potential adjoints of the complete electronic density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_install_metric(ks_env, dense)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)

      INTEGER                                            :: k, n
      REAL(dp)                                           :: defect, tolerance
      TYPE(dbcsr_p_type), POINTER                        :: metric(:), metric_k(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, upf_inverse=state, uspp=uspp)
      CPASSERT(ASSOCIATED(state) .AND. ASSOCIATED(uspp))
      CALL check_geometry(ks_env, state)
      CPASSERT(state%density_evaluations == 0 .AND. state%operator_evaluations == 0)
      n = SIZE(dense, 1)
      CPASSERT(n > 0 .AND. SIZE(dense, 2) == n .AND. SIZE(dense, 3) > 0)
      DO k = 1, SIZE(dense, 3)
         tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(dense(:, :, k))))
         defect = MAXVAL(ABS(dense(:, :, k) - CONJG(TRANSPOSE(dense(:, :, k)))))
         CPASSERT(defect <= tolerance)
      END DO
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(dense) == SHAPE(state%metric_k)))
         state%metric_k(:, :, :) = dense
         CALL get_ks_env(ks_env, matrix_metric_kp=metric_k)
         CALL register_bloch(state, metric_k, kpoint_slot_s, state%metric_k)
      ELSE
         CPASSERT(SIZE(dense, 3) == 1)
         CALL get_ks_env(ks_env, matrix_metric=metric)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, dense(:, :, 1), metric(1)%matrix, real_part, imaginary)
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_copy(metric(1)%matrix, real_part)
         CALL dbcsr_add(uspp%ao_pattern, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_set(uspp%ao_pattern, 0.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END IF
      CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
   END SUBROUTINE qs_upf_inverse_scf_install_metric

! **************************************************************************************************
!> \brief Add the complete common Coulomb AO operator once after fresh core and XC assembly.
!>        The caller must exclude the earlier PW/one-center Hartree operators from that assembly.
!>        Stored Coulomb operators must come from the current accepted native density evaluation.
!> \param ks_env Current native inverse state and newly assembled spin Hamiltonians.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_add_coulomb(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      INTEGER                                            :: spin
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, matrix_ks_kp=source)
      CPASSERT(ASSOCIATED(state) .AND. ASSOCIATED(source))
      CALL check_geometry(ks_env, state)
      CPASSERT(ASSOCIATED(state%coulomb))
      CPASSERT(state%coulomb%ready .AND. ALLOCATED(state%hartree_k))
      CPASSERT(state%coulomb_density_evaluation == state%density_evaluations)
      CPASSERT(state%coulomb_operator_evaluation < state%operator_evaluations)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(state%hartree_k) == SHAPE(state%core_k)))
         DO spin = 1, SIZE(state%ks_k, 4)
            state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + state%hartree_k
         END DO
         CALL register_bloch_spin(state, source)
      ELSE
         CPASSERT(SIZE(source, 2) == 1 .AND. SIZE(state%hartree_k, 3) == 1)
         DO spin = 1, SIZE(source, 1)
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%hartree_k(:, :, 1), &
                                               source(spin, 1)%matrix, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(source(spin, 1)%matrix, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END DO
      END IF
      state%coulomb_operator_evaluation = state%operator_evaluations
   END SUBROUTINE qs_upf_inverse_scf_add_coulomb

! **************************************************************************************************
!> \brief Evaluate the original PAW one-center functional from the accepted native Gaussian density.
!>        All spin densities and global k weights enter the same atomic functional before differentiation.
!> \param ks_env Current inverse state and native density.
!> \param xc_section Activated native XC section, including its density and gradient cutoffs.
!> \param energies PAW Hartree, XC and frozen-core constant, each counted once per atom.
!> \param exchange Optional native HF contributions, including their physical interaction parameters.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_paw_evaluate(ks_env, xc_section, energies, exchange)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(dp), INTENT(OUT)                              :: energies(3)
      TYPE(hfx_type), INTENT(IN), OPTIONAL               :: exchange(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :)
      INTEGER                                            :: ikind, nao, nk, ns, spin
      LOGICAL                                            :: fields_only
      REAL(dp)                                           :: density_cutoff, gradient_cutoff
      REAL(dp), ALLOCATABLE                              :: core_energy(:)
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(paw_potential_type), ALLOCATABLE              :: core_potential(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_orbitals_type), POINTER        :: orbital_factors
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(section_vals_type), POINTER                   :: functional
      TYPE(skala_density_constraints_type), POINTER      :: samples

      energies = 0.0_dp
      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho, dft_control=control, qs_kind_set=kinds, &
                      para_env=para_env, skala_constraints=samples)
      IF (.NOT. ASSOCIATED(state)) RETURN
      IF (.NOT. ANY(state%paw%active)) RETURN
      CALL check_geometry(ks_env, state)
      ns = control%nspins
      state%paw_density_evaluation = -1
      fields_only = .FALSE.
      IF (ASSOCIATED(samples)) fields_only = skala_density_samples_only(samples)
      IF (PRESENT(exchange) .AND. .NOT. fields_only) THEN
         ALLOCATE (core_energy(SIZE(kinds)), SOURCE=0.0_dp)
         ALLOCATE (core_potential(SIZE(kinds)))
         DO ikind = 1, SIZE(kinds)
            IF (.NOT. state%paw(ikind)%active) CYCLE
            ASSOCIATE (source => kinds(ikind)%sgp_potential)
               ALLOCATE (core_potential(ikind)%matrix(source%upf_projectors%nproj, source%upf_projectors%nproj, 1))
               CALL qs_upf_inverse_paw_core_prepare(source, state%paw(ikind), exchange, ns, &
                                                    core_energy(ikind), core_potential(ikind)%matrix(:, :, 1), para_env, &
                                                    ASSOCIATED(state%bloch%kpoints))
            END ASSOCIATE
         END DO
      END IF
      NULLIFY (orbital_factors)
      IF (state%orbital_factors%density_evaluation == state%density_evaluations) orbital_factors => state%orbital_factors
      nk = 1
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         nk = SIZE(state%bloch%weights)
         nao = SIZE(state%bloch%frames(1)%ao%coefficients, 2)
      ELSE
         nao = SIZE(state%frame%ao%coefficients, 2)
         CALL qs_rho_get(rho, rho_ao_kp=density)
      END IF
      IF (ALLOCATED(state%paw_density)) DEALLOCATE (state%paw_density, state%paw_operator)
      ALLOCATE (state%paw_density(nao, nao, nk, ns), state%paw_operator(nao, nao, nk, ns))
      DO spin = 1, ns
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
            state%paw_density(:, :, :, spin) = matrix
         ELSE
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, density(spin, 1)%matrix, gamma)
            state%paw_density(:, :, 1, spin) = gamma
         END IF
      END DO
      functional => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      CALL section_vals_val_get(xc_section, "DENSITY_CUTOFF", r_val=density_cutoff)
      CALL section_vals_val_get(xc_section, "GRADIENT_CUTOFF", r_val=gradient_cutoff)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_upf_inverse_paw_evaluate(state%paw, state%bloch%frames, state%paw_density, state%bloch%weights, &
                                          functional, density_cutoff, gradient_cutoff, energies, &
                                          state%paw_operator, state%paw_potential, &
                                          semilocal_xc=.NOT. ALLOCATED(state%paw_reconstruction), &
                           core_energy=core_energy, core_potential=core_potential, samples=samples, orbital_factors=orbital_factors)
      ELSE
         CALL qs_upf_inverse_paw_evaluate(state%paw, [state%frame], state%paw_density, [1.0_dp], &
                                          functional, density_cutoff, gradient_cutoff, energies, &
                                          state%paw_operator, state%paw_potential, &
                                          semilocal_xc=.NOT. ALLOCATED(state%paw_reconstruction), &
                           core_energy=core_energy, core_potential=core_potential, samples=samples, orbital_factors=orbital_factors)
      END IF
      IF (fields_only) RETURN
      energies(3) = energies(3) + state%gth_paw_energy
      state%paw_density_evaluation = state%density_evaluations
   END SUBROUTINE qs_upf_inverse_scf_paw_evaluate

! **************************************************************************************************
!> \brief Add PAW operators once after the complete smooth and GAPW operators have been assembled.
!> \param ks_env Current inverse state and newly assembled native spin Hamiltonians.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_add_paw(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      INTEGER                                            :: spin
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, matrix_ks_kp=source)
      IF (.NOT. ASSOCIATED(state)) RETURN
      IF (.NOT. ALLOCATED(state%paw_operator)) RETURN
      CALL check_geometry(ks_env, state)
      CPASSERT(state%paw_density_evaluation == state%density_evaluations)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         state%ks_k(:, :, :, :) = state%ks_k + state%paw_operator
         CALL register_bloch_spin(state, source)
      ELSE
         DO spin = 1, SIZE(source, 1)
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%paw_operator(:, :, 1, spin), &
                                               source(spin, 1)%matrix, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(source(spin, 1)%matrix, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_scf_add_paw

! **************************************************************************************************
!> \brief Test explicit attachment; full-wave data alone never activates this representation.
!> \param ks_env ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION qs_upf_inverse_scf_active(ks_env) RESULT(active)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env

      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      active = ASSOCIATED(state)
      IF (active) active = state%enabled
   END FUNCTION qs_upf_inverse_scf_active

! **************************************************************************************************
!> \brief Test whether PAW supplies joint reconstructed valence and original AE core XC fields.
!> \param ks_env Native inverse environment.
!> \return True only for the explicitly prepared learned PAW composite.
! **************************************************************************************************
   LOGICAL FUNCTION qs_upf_inverse_scf_paw_composite(ks_env) RESULT(active)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env

      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      active = .FALSE.
      IF (.NOT. ASSOCIATED(state)) RETURN
      active = state%enabled .AND. ALLOCATED(state%paw_reconstruction)
   END FUNCTION qs_upf_inverse_scf_paw_composite

! **************************************************************************************************
!> \brief Build the original short-range local, Dion and transformed kinetic operator.
!>        The long-range ionic/core Coulomb term remains in native Poisson energy accounting.
!> \param ks_env ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_core(ks_env, symmetrize_guess)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: atomic_t(:, :), gaussian_local(:, :, :), &
                                                            gth_operator(:, :, :), &
                                                            gth_residual(:, :)
      INTEGER                                            :: axis
      REAL(dp)                                           :: fixed_core
      TYPE(dbcsr_p_type), POINTER                        :: h(:), kinetic(:), overlap(:)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: gth_r, local_r, unit_tau, zero_density, &
                                                            zeros(3)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL core_bloch(ks_env, state, symmetrize_guess)
         RETURN
      END IF
      CALL get_ks_env(ks_env, upf_inverse=state, &
                      matrix_h=h, kinetic=kinetic, matrix_s=overlap, pw_env=pw_env, &
                      qs_kind_set=kinds, particle_set=atoms)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      grid => pool%pw_grid
      CALL local_r%create(grid)
      CALL unit_tau%create(grid)
      CALL zero_density%create(grid)
      unit_tau%array = 1.0_dp
      zero_density%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      IF (ALLOCATED(state%gaussian_kinetic)) THEN
         CALL atomic_kinetic(state, state%frame, kinds, 1, atomic_t)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, atomic_t, overlap(1)%matrix, real_part, imaginary)
         unit_tau%array = 0.0_dp
      ELSE
         CALL qs_upf_inverse_grid_integrate(state%frame, zero_density, zeros, unit_tau, overlap(1)%matrix, &
                                            real_part, imaginary)
      END IF
      CALL check_real(state, real_part, imaginary)
      CALL dbcsr_copy(kinetic(1)%matrix, real_part)
      CALL dbcsr_release(real_part)
      CALL dbcsr_release(imaginary)
      CALL local_potential(ks_env, grid, state%frame%ao%positions, local_r)
      IF (state%native_gaussian) THEN
         ALLOCATE (gaussian_local, MOLD=state%gaussian_kinetic)
         CALL qs_upf_inverse_background_integrate(state%gaussian, potential=local_r, &
                                                  ao_operators=gaussian_local, ks_env=ks_env)
         CALL qs_upf_inverse_grid_integrate_dense(state%frame, local_r, zeros, unit_tau, atomic_t, &
                                                  projector_operator=state%frame%ao%dion, augmentation=state%augmentation, &
                                                  fourier_charge=.TRUE., orbital_fields=.FALSE.)
         atomic_t(:, :) = atomic_t + gaussian_local(:, :, 1)
      ELSE
         CALL qs_upf_inverse_grid_integrate_dense(state%frame, local_r, zeros, unit_tau, atomic_t, &
                                                  projector_operator=state%frame%ao%dion, &
                                                  augmentation=state%augmentation, fourier_charge=.TRUE.)
      END IF
      CALL gth_core_operator(ks_env, state, state%frame, OPERATOR=atomic_t)
      CALL gth_paw_core_energy(ks_env, state, state%frame, fixed_core)
      state%gth_paw_energy = fixed_core
      IF (state%native_gth_local) THEN
         ALLOCATE (gth_operator(state%gaussian%nao, state%gaussian%nao, SIZE(state%gaussian%weights)))
         CALL qs_upf_inverse_gth_local_matrix(ks_env, state%gaussian, gth_operator)
         CALL gth_r%create(grid)
         CALL qs_upf_inverse_gth_local_field(ks_env, state%frame, gth_r)
         CALL qs_upf_inverse_gth_local_residual(state%frame, state%augmentation, gth_r, &
                                                .NOT. state%native_gaussian, OPERATOR=gth_residual)
         atomic_t(:, :) = atomic_t + gth_operator(:, :, 1) + gth_residual
         CALL gth_r%release()
      END IF
      CALL qs_upf_inverse_matrix_scatter(state%frame%ao, atomic_t, overlap(1)%matrix, real_part, imaginary)
      CALL check_real(state, real_part, imaginary)
      CALL dbcsr_copy(h(1)%matrix, real_part)
      IF (ALLOCATED(state%gaussian_kinetic)) CALL dbcsr_add(h(1)%matrix, kinetic(1)%matrix, 1.0_dp, 1.0_dp)
      CALL dbcsr_release(real_part)
      CALL dbcsr_release(imaginary)
      CALL local_r%release()
      CALL unit_tau%release()
      CALL zero_density%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_core

! **************************************************************************************************
!> \brief Native spin density update with original Fourier Q and the same charge metric.
!> \param ks_env ...
!> \param rho_struct Native AO/grid density with occupations in its density matrices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_collocate(ks_env, rho_struct)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(qs_rho_type), INTENT(INOUT)                   :: rho_struct

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :)
      INTEGER                                            :: k, spin
      REAL(dp), POINTER                                  :: total(:)
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :)
      TYPE(pw_c1d_gs_type)                               :: gaussian_rho_g, gaussian_tau_g
      TYPE(pw_c1d_gs_type), POINTER                      :: rho_g(:), tau_g(:)
      TYPE(pw_r3d_rs_type)                               :: gaussian_rho, gaussian_tau, tau
      TYPE(pw_r3d_rs_type), POINTER                      :: rho_r(:), tau_r(:)
      TYPE(qs_ks_env_type), POINTER                      :: native_ks
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL qs_rho_get(rho_struct, rho_ao_kp=density, rho_r=rho_r, rho_g=rho_g, tot_rho_r=total, tau_r=tau_r, tau_g=tau_g)
      IF (ALLOCATED(state%kinetic_cache)) THEN
         CPASSERT(ASSOCIATED(tau_r) .AND. ASSOCIATED(tau_g))
         CPASSERT(SIZE(tau_r) == SIZE(density, 1))
         CPASSERT(SIZE(tau_g) == SIZE(density, 1))
      END IF
      IF (.NOT. ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(SIZE(density, 2) == 1)
      END IF
      CALL tau%create(rho_r(1)%pw_grid)
      IF (state%native_gaussian) THEN
         CALL gaussian_rho%create(rho_r(1)%pw_grid)
         CALL gaussian_rho_g%create(rho_r(1)%pw_grid)
         CALL gaussian_tau%create(rho_r(1)%pw_grid)
         CALL gaussian_tau_g%create(rho_r(1)%pw_grid)
      END IF
      DO spin = 1, SIZE(density, 1)
         IF (state%gaussian_background) THEN
            CPASSERT(ASSOCIATED(state%coulomb))
            CPASSERT(state%coulomb%ready)
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
            ELSE
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, density(spin, 1)%matrix, gamma)
               ALLOCATE (matrix(SIZE(gamma, 1), SIZE(gamma, 2), 1))
               matrix(:, :, 1) = gamma
               DEALLOCATE (gamma)
            END IF
            native_ks => ks_env
            IF (ALLOCATED(state%kinetic_cache)) THEN
               CALL qs_upf_inverse_background_collocate(state%coulomb%background, native_ks, matrix, &
                                                        rho_r(spin), rho_g(spin), &
                                                        kinetic=tau_r(spin), kinetic_gspace=tau_g(spin))
            ELSE
               CALL qs_upf_inverse_background_collocate(state%coulomb%background, native_ks, matrix, rho_r(spin), rho_g(spin))
            END IF
            ! The soft-grid integral excludes the center charge. Count the complete electronic source.
            total(spin) = 0.0_dp
            DO k = 1, SIZE(matrix, 3)
               total(spin) = total(spin) - state%coulomb%weights(k)* &
                             REAL(SUM(matrix(:, :, k)*CONJG(state%coulomb%metric(:, :, k))), dp)
            END DO
            DEALLOCATE (matrix)
            CYCLE
         ELSE IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_collocate(state%bloch, spin, rho_r(spin), tau=tau, kinetic=state%kinetic_cache, &
                                                  orbital_fields=.NOT. state%native_gaussian)
         ELSE
            CALL qs_upf_inverse_grid_collocate(state%frame, density(spin, 1)%matrix, rho_r(spin), tau=tau, &
                                               augmentation=state%augmentation, fourier_charge=.TRUE., &
                                               kinetic=state%kinetic_cache, orbital_fields=.NOT. state%native_gaussian)
         END IF
         IF (state%native_gaussian) THEN
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
            ELSE
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, density(spin, 1)%matrix, gamma)
               ALLOCATE (matrix(SIZE(gamma, 1), SIZE(gamma, 2), 1))
               matrix(:, :, 1) = gamma
               DEALLOCATE (gamma)
            END IF
            native_ks => ks_env
            IF (ALLOCATED(state%kinetic_cache)) THEN
               CALL qs_upf_inverse_background_collocate(state%gaussian, native_ks, matrix, gaussian_rho, gaussian_rho_g, &
                                                        kinetic=gaussian_tau, kinetic_gspace=gaussian_tau_g)
               tau%array = tau%array + gaussian_tau%array
            ELSE
               CALL qs_upf_inverse_background_collocate(state%gaussian, native_ks, matrix, gaussian_rho, gaussian_rho_g)
            END IF
            rho_r(spin)%array = rho_r(spin)%array + gaussian_rho%array
            DEALLOCATE (matrix)
         END IF
         IF (ALLOCATED(state%kinetic_cache)) THEN
            tau_r(spin)%array = tau%array
            CALL pw_transfer(tau_r(spin), tau_g(spin))
         END IF
         CALL pw_transfer(rho_r(spin), rho_g(spin))
         total(spin) = pw_integrate_function(rho_r(spin), isign=-1)
      END DO
      CALL qs_rho_set(rho_struct, rho_r_valid=.TRUE., rho_g_valid=.TRUE.)
      IF (ALLOCATED(state%kinetic_cache)) THEN
         CALL qs_rho_set(rho_struct, tau_r_valid=.TRUE., tau_g_valid=.TRUE.)
      END IF
      CALL tau%release()
      IF (state%native_gaussian) THEN
         CALL gaussian_rho%release()
         CALL gaussian_rho_g%release()
         CALL gaussian_tau%release()
         CALL gaussian_tau_g%release()
      END IF
      state%density_evaluations = state%density_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_collocate

! **************************************************************************************************
!> \brief Integrate the native folded Hartree/XC potential through the same inverse density adjoint.
!> \param ks_env ...
!> \param potential Native potential, already including the spectral XC gradient adjoint.
!> \param hamiltonian Native spin Hamiltonian, incremented.
!> \param weighted Whether potential already contains the native dvol factor.
!> \param spin ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_integrate(ks_env, potential, hamiltonian, weighted, spin)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      TYPE(dbcsr_type), INTENT(INOUT)                    :: hamiltonian
      LOGICAL, INTENT(IN)                                :: weighted
      INTEGER, INTENT(IN), OPTIONAL                      :: spin

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :, :), gaussian(:, :, :), &
                                                            matrix(:, :)
      INTEGER                                            :: axis
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:)
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(pw_r3d_rs_type)                               :: unweighted, zero_tau, zeros(3)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL unweighted%create(potential%pw_grid)
      unweighted%array = potential%array
      IF (weighted) CALL pw_scale(unweighted, 1.0_dp/potential%pw_grid%dvol)
      CALL zero_tau%create(potential%pw_grid)
      zero_tau%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(potential%pw_grid)
         zeros(axis)%array = 0.0_dp
      END DO
      IF (state%native_gaussian) THEN
         ALLOCATE (gaussian, MOLD=state%gaussian_kinetic)
         CALL qs_upf_inverse_background_integrate(state%gaussian, potential=unweighted, &
                                                  ao_operators=gaussian, ks_env=ks_env)
      END IF
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(PRESENT(spin))
         CALL qs_upf_inverse_kpoints_integrate(state%bloch, unweighted, zeros, zero_tau, native, dense, &
                                               orbital_fields=.NOT. state%native_gaussian)
         CALL qs_upf_inverse_kpoints_release_operators(native)
         IF (state%native_gaussian) dense(:, :, :) = dense + gaussian
         state%ks_k(:, :, :, spin) = state%core_k + dense
         IF (ALLOCATED(state%xc%operators)) THEN
            state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + state%xc%operators(:, :, :, spin)
         END IF
         IF (ALLOCATED(state%exchange_k)) THEN
            state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + state%exchange_k(:, :, :, spin)
         END IF
         CALL get_ks_env(ks_env, matrix_ks_kp=source)
         CALL register_bloch_spin(state, source)
      ELSE
         IF (state%native_gaussian) THEN
            CALL qs_upf_inverse_grid_integrate_dense(state%frame, unweighted, zeros, zero_tau, matrix, &
                                                     augmentation=state%augmentation, fourier_charge=.TRUE., &
                                                     orbital_fields=.FALSE.)
            matrix(:, :) = matrix + gaussian(:, :, 1)
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, matrix, hamiltonian, real_part, imaginary)
         ELSE
            CALL qs_upf_inverse_grid_integrate(state%frame, unweighted, zeros, zero_tau, hamiltonian, &
                                               real_part, imaginary, augmentation=state%augmentation, fourier_charge=.TRUE.)
         END IF
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
         IF (ALLOCATED(state%xc%operators)) THEN
            CPASSERT(PRESENT(spin))
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%xc%operators(:, :, 1, spin), &
                                               hamiltonian, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END IF
      END IF
      CALL unweighted%release()
      CALL zero_tau%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
      state%operator_evaluations = state%operator_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_integrate

! **************************************************************************************************
!> \brief Add the native kinetic XC adjoint through the same augmented tau map used by collocation.
!>        The bare USPP soft kinetic operator remains part of the separate core Hamiltonian.
!> \param ks_env Live inverse environment after scalar-potential integration.
!> \param potential Native potential conjugate to tau, without the grid volume element.
!> \param hamiltonian Native Gamma spin Hamiltonian, incremented.
!> \param spin Native spin index, including Bloch direct operators.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_integrate_kinetic(ks_env, potential, hamiltonian, spin)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      TYPE(dbcsr_type), INTENT(INOUT)                    :: hamiltonian
      INTEGER, INTENT(IN)                                :: spin

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :, :), gaussian(:, :, :), &
                                                            matrix(:, :)
      INTEGER                                            :: axis
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:)
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(pw_r3d_rs_type)                               :: zero, zeros(3)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CPASSERT(ALLOCATED(state%kinetic_cache))
      CALL check_geometry(ks_env, state)
      CALL zero%create(potential%pw_grid)
      zero%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(potential%pw_grid)
         zeros(axis)%array = 0.0_dp
      END DO
      IF (state%native_gaussian) THEN
         ALLOCATE (gaussian, MOLD=state%gaussian_kinetic)
         CALL qs_upf_inverse_background_integrate(state%gaussian, potential=potential, &
                                                  ao_operators=gaussian, kinetic=.TRUE., ks_env=ks_env)
      END IF
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_upf_inverse_kpoints_integrate(state%bloch, zero, zeros, potential, native, dense, state%kinetic_cache, &
                                               orbital_fields=.NOT. state%native_gaussian, charge=.FALSE.)
         CALL qs_upf_inverse_kpoints_release_operators(native)
         IF (state%native_gaussian) dense(:, :, :) = dense + gaussian
         state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + dense
         CALL get_ks_env(ks_env, matrix_ks_kp=source)
         CALL register_bloch_spin(state, source)
      ELSE
         IF (state%native_gaussian) THEN
            CALL qs_upf_inverse_grid_integrate_dense(state%frame, zero, zeros, potential, matrix, &
                                                     kinetic=state%kinetic_cache, orbital_fields=.FALSE.)
            matrix(:, :) = matrix + gaussian(:, :, 1)
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, matrix, hamiltonian, real_part, imaginary)
         ELSE
            CALL qs_upf_inverse_grid_integrate(state%frame, zero, zeros, potential, hamiltonian, &
                                               real_part, imaginary, kinetic=state%kinetic_cache)
         END IF
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END IF
      CALL zero%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_integrate_kinetic

! **************************************************************************************************
!> \brief Insert the Gaussian soft-grid XC adjoint and the matching direct atomic XC operator.
!>        Dense per-k operators contain neither mesh weights nor a Hartree contribution.
!> \param ks_env Current inverse native environment.
!> \param dense Gaussian background transpose of the folded XC potential.
!> \param hamiltonian Native Gamma spin matrix, incremented; Bloch values use the direct provider.
!> \param spin Native spin index.
!> \param additive Add a common AO correction to any assembled inverse Hamiltonian without repeating atomic XC.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_integrate_background(ks_env, dense, hamiltonian, spin, additive)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: hamiltonian
      INTEGER, INTENT(IN)                                :: spin
      LOGICAL, INTENT(IN), OPTIONAL                      :: additive

      COMPLEX(dp), ALLOCATABLE                           :: operator(:, :, :)
      LOGICAL                                            :: add_to_current
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      add_to_current = .FALSE.
      IF (PRESENT(additive)) add_to_current = additive
      IF (.NOT. add_to_current) THEN
         CPASSERT(state%gaussian_background .AND. ASSOCIATED(state%coulomb))
      END IF
      ALLOCATE (OPERATOR, SOURCE=dense)
      IF (.NOT. add_to_current .AND. ALLOCATED(state%xc%operators)) THEN
         OPERATOR(:, :, :) = OPERATOR + state%xc%operators(:, :, :, spin)
      END IF
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(OPERATOR) == SHAPE(state%core_k)))
         IF (add_to_current) THEN
            state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + OPERATOR
         ELSE
            state%ks_k(:, :, :, spin) = state%core_k + OPERATOR
            IF (ALLOCATED(state%exchange_k)) THEN
               state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + state%exchange_k(:, :, :, spin)
            END IF
         END IF
         CALL get_ks_env(ks_env, matrix_ks_kp=source)
         CALL register_bloch_spin(state, source)
      ELSE
         CPASSERT(SIZE(OPERATOR, 3) == 1)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, OPERATOR(:, :, 1), hamiltonian, real_part, imaginary)
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END IF
      IF (.NOT. add_to_current) state%operator_evaluations = state%operator_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_integrate_background

! **************************************************************************************************
!> \brief Joint geometry response of the inverse core Hamiltonian and its charge metric.
!>        Differentiates the inverse kinetic correction, original Dion, short-range potentials and Q.
!>        The general frame includes soft kinetic energy. For an atomic frame, the native Gaussian
!>        kinetic response is contracted separately by qs_upf_inverse_scf_response.
!>        Gaussian ionic/core electrostatics remains in the native Poisson and core-energy terms.
!> \param ks_env Native kinds and their original radial potentials; geometry is not modified.
!> \param frame Prepared inverse fields at the geometry being differentiated.
!> \param augmentation Original charge kernels shared with the density map.
!> \param grid Native physical-cell grid of frame.
!> \param atom_response Cartesian response of every native atom.
!> \param cell_response Lattice-vector response, including its reciprocal and volume effects.
!> \param reduced_k_response Reduced Bloch-vector response, zero for cell stress.
!> \param core_response New replicated core-Hamiltonian response without occupation/k weights.
!> \param metric_response Response of the radial-Q metric, unallocated when full GAPW supplies the metric.
!> \param orbital_fields Include soft-orbital grid responses. False retains only augmentation and kinetic corrections.
!> \param coefficients_response Optional owned coefficient response for this frame and geometry variation.
!> \param include_atomic_kinetic Include the reconstruction kinetic response, unless contracted separately.
!> \param vdensity Optional self-consistent scalar potential to integrate with the local potential.
!> \param vgradient Gradient potentials, required with vdensity.
!> \param vtau Kinetic-density potential, required with vdensity.
!> \param charge Share the Fourier Q integrals across Bloch frames for this variation.
!> \param ionic_local Shared local UPF potential, including vdensity when supplied.
!> \param ionic_response Shared derivative of the local UPF potential.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_core_response(ks_env, frame, augmentation, grid, atom_response, cell_response, &
                                               reduced_k_response, core_response, metric_response, orbital_fields, &
                                               coefficients_response, include_atomic_kinetic, vdensity, vgradient, vtau, &
                                               charge, ionic_local, ionic_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation
      TYPE(pw_grid_type), POINTER                        :: grid
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: core_response(:, :), &
                                                            metric_response(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: orbital_fields
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: coefficients_response(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: include_atomic_kinetic
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: vdensity, vgradient(3), vtau
      TYPE(qs_upf_inverse_grid_charge_type), &
         INTENT(INOUT), OPTIONAL                         :: charge
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: ionic_local, ionic_response

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_upf_inverse_scf_core_response'

      COMPLEX(dp), ALLOCATABLE                           :: atomic_m(:, :), atomic_t(:, :), &
                                                            dm(:, :), dt(:, :), dw(:, :)
      INTEGER                                            :: axis, timing_handle
      LOGICAL                                            :: use_atomic_kinetic, use_orbitals
      TYPE(pw_r3d_rs_type)                               :: local_r, local_response, unit_tau, zero, &
                                                            zeros(3)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL timeset(routineN, timing_handle)
      use_orbitals = .TRUE.
      IF (PRESENT(orbital_fields)) use_orbitals = orbital_fields
      use_atomic_kinetic = .TRUE.
      IF (PRESENT(include_atomic_kinetic)) use_atomic_kinetic = include_atomic_kinetic
      CALL get_ks_env(ks_env, qs_kind_set=kinds, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL zero%create(grid)
      zero%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      IF (PRESENT(vdensity)) THEN
         CPASSERT(PRESENT(vgradient) .AND. PRESENT(vtau))
         ! The analytic kinetic matrix is separate. Only the XC tau potential acts on kinetic augmentation.
         CPASSERT(ALLOCATED(frame%ao%atomic_cache))
         CALL qs_upf_inverse_grid_response(frame, augmentation, frame%ao%radial_q, ionic_local, vgradient, vtau, &
                                           atom_response, cell_response, reduced_k_response, ionic_response, zeros, zero, &
                                           core_response, metric_response, frame%ao%dion, kinetic=state%kinetic_cache, &
                                           orbital_fields=orbital_fields, saved_coefficients_response=dw, &
                                           compute_metric=.NOT. ASSOCIATED(state%coulomb), charge=charge)
      ELSE
         CALL unit_tau%create(grid)
         unit_tau%array = 1.0_dp
         IF (ALLOCATED(frame%ao%atomic_cache)) unit_tau%array = 0.0_dp
         CALL qs_upf_inverse_grid_response(frame, augmentation, frame%ao%radial_q, ionic_local, zeros, unit_tau, &
                                           atom_response, cell_response, reduced_k_response, ionic_response, zeros, zero, &
                                           core_response, metric_response, frame%ao%dion, orbital_fields=orbital_fields, &
                                           saved_coefficients_response=dw, compute_metric=.NOT. ASSOCIATED(state%coulomb), &
                                           charge=charge)
         CALL unit_tau%release()
      END IF
      IF (ALLOCATED(frame%ao%atomic_cache) .AND. use_atomic_kinetic) THEN
         CALL qs_upf_inverse_atomic_operators(frame%ao, frame%ao%radial_q, atomic_t, atomic_m, dt, dm, &
                                              atom_response, cell_response, reduced_k_response, dw, kinds)
         core_response(:, :) = core_response + dt
      END IF
      CALL gth_core_operator(ks_env, state, frame, response=core_response, coefficients_response=dw, &
                             atom_response=atom_response, cell_response=cell_response, &
                             reduced_k_response=reduced_k_response)
      IF (qs_upf_inverse_gth_local_active(kinds)) THEN
         CALL local_r%create(grid)
         CALL local_response%create(grid)
         CALL qs_upf_inverse_gth_local_field(ks_env, frame, local_r, local_response, atom_response, cell_response)
         CALL qs_upf_inverse_gth_local_residual(frame, augmentation, local_r, use_orbitals, response=dt, &
                                                potential_response=local_response, atom_response=atom_response, &
                                                cell_response=cell_response, reduced_k_response=reduced_k_response, &
                                                coefficients_response=dw)
         core_response(:, :) = core_response + dt
         CALL local_r%release()
         CALL local_response%release()
      END IF
      IF (PRESENT(coefficients_response)) CALL MOVE_ALLOC(dw, coefficients_response)
      CALL zero%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
      CALL timestop(timing_handle)
   END SUBROUTINE qs_upf_inverse_scf_core_response

! **************************************************************************************************
!> \brief Contract joint inverse operator and metric responses with native stationary P and W.
!>        W must have been prepared by the native energy-weighted-density service after SCF.
!>        Each k-point mesh weight is applied once, after replicated AO contractions.
!>        Ionic/core, Poisson-kernel and explicit XC measure responses remain separate energy terms.
!> \param ks_env Converged native inverse SCF state and prepared energy-weighted densities.
!> \param vdensity Unweighted primitive spin potentials conjugate to density.
!> \param vgradient Unweighted primitive spin potentials conjugate to Cartesian gradients.
!> \param vtau Unweighted primitive spin potentials conjugate to smooth kinetic density.
!> \param atom_response Cartesian response of all native atoms.
!> \param cell_response Lattice-vector response, with fixed fractional grid rows.
!> \param reduced_k_response Response of all actual reduced k vectors, or one column at Gamma.
!> \param response Stationary electronic response, including the metric constraint.
!> \param metric_response Signed metric contribution, zero when the caller supplies the full-GAPW metric.
!> \param coefficients_response Optional owned per-k coefficient responses for this geometry variation.
!> \param summed_density Optional accepted spin-summed matrix for the full-GAPW core-only response.
!>        Its folded grid potentials are zero and the native Gaussian and GTH gradients are separate.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_response(ks_env, vdensity, vgradient, vtau, atom_response, cell_response, &
                                          reduced_k_response, response, metric_response, coefficients_response, summed_density)
      TYPE(qs_ks_env_type), INTENT(INOUT), TARGET        :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN), TARGET           :: vdensity(:), vgradient(:, :), vtau(:)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response, metric_response
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: coefficients_response(:, :, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: summed_density(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_upf_inverse_scf_response'

      COMPLEX(dp), ALLOCATABLE :: atomic_core(:, :, :), atomic_m(:, :), atomic_t(:, :), &
         core(:, :, :), density(:, :, :), dm(:, :), dt(:, :), dw(:, :), dw_all(:, :, :), &
         energy_weighted(:, :, :), matrix(:, :), metric(:, :, :), metric_part(:, :)
      INTEGER                                            :: active_potential, axis, component, ik, &
                                                            info, nk, nspin, timing_handle
      LOGICAL                                            :: grid_metric, joint_grid
      REAL(dp) :: cell_inverse(3, 3), foreign_energy, foreign_response, native_metric, &
         native_response, paw_response, strain(3, 3), weight
      REAL(dp), ALLOCATABLE                              :: relative_motion(:, :)
      TYPE(dbcsr_p_type), POINTER                        :: density_gamma(:, :), energy_gamma(:)
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: local_r, local_response, zero, zeros(3)
      TYPE(pw_r3d_rs_type), POINTER                      :: joint_density, joint_gradient(:), &
                                                            joint_tau
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_grid_charge_type)              :: core_charge
      TYPE(qs_upf_inverse_grid_type), POINTER            :: reference_frame
      TYPE(qs_upf_inverse_orbitals_type), POINTER        :: orbital_factors
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL timeset(routineN, timing_handle)
      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho, qs_kind_set=kinds)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      nspin = SIZE(vdensity)
      CPASSERT(ALL(SHAPE(vgradient) == [3, nspin]) .AND. SIZE(vtau) == nspin)
      grid => vdensity(1)%pw_grid
      CPASSERT(ASSOCIATED(grid))
      grid_metric = .NOT. ASSOCIATED(state%coulomb)
      CPASSERT(grid_metric .OR. .NOT. state%native_gaussian)
      ! Both potentials use the same soft fields and inverse coefficient response for one spin.
      joint_grid = nspin == 1 .AND. ALLOCATED(state%gaussian_kinetic) .AND. &
                   .NOT. (state%native_gaussian .OR. ASSOCIATED(state%coulomb))
      NULLIFY (joint_density, joint_gradient, joint_tau)
      IF (joint_grid) THEN
         joint_density => vdensity(1)
         joint_gradient => vgradient(:, 1)
         joint_tau => vtau(1)
      END IF
      CALL zero%create(grid)
      zero%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      nk = 1
      IF (ASSOCIATED(state%bloch%kpoints)) nk = SIZE(state%bloch%weights)
      CPASSERT(ALL(SHAPE(reduced_k_response) == [3, nk]))
      reference_frame => state%frame
      IF (ASSOCIATED(state%bloch%kpoints)) reference_frame => state%bloch%frames(1)
      cell_inverse = reference_frame%ao%cell
      CALL invmat(cell_inverse, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, cell_inverse)
      ! The periodic local potential and its derivative are independent of the orbital k point.
      CALL local_r%create(grid)
      CALL local_response%create(grid)
      CALL local_potential(ks_env, grid, reference_frame%ao%positions, local_r, local_response, atom_response, strain)
      IF (joint_grid) local_r%array = local_r%array + joint_density%array
      IF (state%native_gaussian) THEN
         CPASSERT(ALL(reduced_k_response == 0.0_dp))
         ALLOCATE (relative_motion(3, SIZE(atom_response, 2)))
         relative_motion(:, :) = atom_response - MATMUL(strain, reference_frame%ao%positions)
      END IF
      DO ik = 1, nk
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_scf_core_response(ks_env, state%bloch%frames(ik), state%bloch%augmentation, grid, &
                                                  atom_response, cell_response, reduced_k_response(:, ik), matrix, metric_part, &
                                                  orbital_fields=.NOT. state%native_gaussian, coefficients_response=dw, &
                                                  include_atomic_kinetic=.FALSE., vdensity=joint_density, &
                                                  vgradient=joint_gradient, vtau=joint_tau, charge=core_charge, &
                                                  ionic_local=local_r, ionic_response=local_response)
         ELSE
            CALL qs_upf_inverse_scf_core_response(ks_env, state%frame, state%augmentation, grid, atom_response, &
                                                  cell_response, reduced_k_response(:, ik), matrix, metric_part, &
                                                  orbital_fields=.NOT. state%native_gaussian, coefficients_response=dw, &
                                                  vdensity=joint_density, vgradient=joint_gradient, vtau=joint_tau, &
                                                  ionic_local=local_r, ionic_response=local_response)
         END IF
         IF (ik == 1) THEN
            ALLOCATE (core(SIZE(matrix, 1), SIZE(matrix, 2), nk), dw_all(SIZE(dw, 1), SIZE(dw, 2), nk))
            IF (grid_metric) ALLOCATE (metric, MOLD=core)
         END IF
         dw_all(:, :, ik) = dw
         core(:, :, ik) = matrix
         IF (grid_metric) metric(:, :, ik) = metric_part
      END DO
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         IF (ALLOCATED(state%gaussian_kinetic)) THEN
            ! The defining coefficient responses above require collective grid operations.
            ! Their atomic kinetic corrections contain no collectives and are independent
            ! between physical k-points. Each correction contributes on exactly one rank.
            ALLOCATE (atomic_core, MOLD=core)
            atomic_core = CMPLX(0.0_dp, 0.0_dp, dp)
            DO ik = 1, nk
               IF (MOD(ik - 1, state%bloch%frames(1)%ao%point_comm%num_pe) /= &
                   state%bloch%frames(1)%ao%point_comm%mepos) CYCLE
               CALL qs_upf_inverse_atomic_operators(state%bloch%frames(ik)%ao, state%bloch%frames(ik)%ao%radial_q, &
                                                    atomic_t, atomic_m, dt, dm, atom_response, cell_response, &
                                                    reduced_k_response(:, ik), dw_all(:, :, ik), kinds)
               atomic_core(:, :, ik) = dt
            END DO
            CALL state%bloch%frames(1)%ao%point_comm%sum(atomic_core)
            core(:, :, :) = core + atomic_core
         END IF
      END IF
      response = 0.0_dp
      metric_response = 0.0_dp
      IF (PRESENT(summed_density)) THEN
         CPASSERT(.NOT. grid_metric)
         CPASSERT(ALL(SHAPE(summed_density) == SHAPE(core)))
         DO ik = 1, nk
            weight = 1.0_dp
            IF (ASSOCIATED(state%bloch%kpoints)) weight = state%bloch%weights(ik)
            response = response + weight*REAL(SUM(summed_density(:, :, ik)*TRANSPOSE(core(:, :, ik))), dp)
         END DO
      ELSE IF (.NOT. ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_rho_get(rho, rho_ao_kp=density_gamma)
         CPASSERT(ASSOCIATED(density_gamma))
         CPASSERT(SIZE(density_gamma, 1) == nspin)
         ALLOCATE (density(SIZE(core, 1), SIZE(core, 2), 1))
         IF (grid_metric) THEN
            CALL get_ks_env(ks_env, matrix_w=energy_gamma)
            CPASSERT(ASSOCIATED(energy_gamma))
            CPASSERT(SIZE(energy_gamma) == nspin)
            ALLOCATE (energy_weighted, MOLD=density)
         END IF
      END IF
      DO axis = 1, nspin
         IF (PRESENT(summed_density)) EXIT
         active_potential = 0
         IF (.NOT. joint_grid) THEN
            active_potential = MERGE(1, 0, ANY(vdensity(axis)%array /= 0.0_dp) .OR. ANY(vtau(axis)%array /= 0.0_dp))
            DO component = 1, 3
               IF (ANY(vgradient(component, axis)%array /= 0.0_dp)) active_potential = 1
            END DO
            ! Empty or zero local slabs must follow the same collective response path as other ranks.
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL state%bloch%frames(1)%ao%point_comm%max(active_potential)
            ELSE
               CALL state%frame%ao%point_comm%max(active_potential)
            END IF
         END IF
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_density(state%bloch, axis, density)
            IF (grid_metric) CALL qs_upf_inverse_kpoints_density(state%bloch, axis, energy_weighted, energy_weighted=.TRUE.)
         ELSE
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, density_gamma(axis, 1)%matrix, matrix)
            density(:, :, 1) = matrix
            IF (grid_metric) THEN
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, energy_gamma(axis)%matrix, matrix)
               energy_weighted(:, :, 1) = matrix
            END IF
         END IF
         IF (state%native_gaussian) THEN
            CALL native_grid_response(ks_env, state, density, energy_weighted, local_r, local_response, &
                                      vdensity(axis), vgradient(:, axis), vtau(axis), strain, relative_motion, &
                                      native_response, native_metric)
            response = response + native_response
            metric_response = metric_response + native_metric
         END IF
         BLOCK
            TYPE(qs_upf_inverse_grid_charge_type) :: xc_charge
            DO ik = 1, nk
               weight = 1.0_dp
               IF (ASSOCIATED(state%bloch%kpoints)) THEN
                  weight = state%bloch%weights(ik)
               END IF
               IF (active_potential == 0) THEN
                  matrix(:, :) = CMPLX(0.0_dp, 0.0_dp, dp)
               ELSE IF (ASSOCIATED(state%bloch%kpoints)) THEN
                  CALL qs_upf_inverse_grid_response(state%bloch%frames(ik), state%bloch%augmentation, &
                                                    state%bloch%frames(ik)%ao%radial_q, &
                                                    vdensity(axis), vgradient(:, axis), vtau(axis), atom_response, cell_response, &
                                                    reduced_k_response(:, ik), zero, zeros, zero, matrix, metric_part, &
                                                    kinetic=state%kinetic_cache, orbital_fields=.NOT. state%native_gaussian, &
                                                    known_coefficients_response=dw_all(:, :, ik), compute_metric=.FALSE., &
                                                    charge=xc_charge)
               ELSE
                  CALL qs_upf_inverse_grid_response(state%frame, state%augmentation, state%frame%ao%radial_q, &
                                                    vdensity(axis), vgradient(:, axis), vtau(axis), atom_response, cell_response, &
                                                    reduced_k_response(:, ik), zero, zeros, zero, matrix, metric_part, &
                                                    kinetic=state%kinetic_cache, orbital_fields=.NOT. state%native_gaussian, &
                                                    known_coefficients_response=dw_all(:, :, ik), compute_metric=.FALSE.)
               END IF
               response = response + weight*REAL(SUM(density(:, :, ik)*TRANSPOSE(core(:, :, ik) + matrix)), dp)
               IF (grid_metric) THEN
                  metric_response = metric_response - weight*REAL(SUM(energy_weighted(:, :, ik)*TRANSPOSE(metric(:, :, ik))), dp)
               END IF
            END DO
         END BLOCK
      END DO
      CALL local_r%release()
      CALL local_response%release()
      IF (ALLOCATED(state%paw_potential)) THEN
         CPASSERT(state%paw_density_evaluation == state%density_evaluations)
         NULLIFY (orbital_factors)
         IF (state%orbital_factors%density_evaluation == state%density_evaluations) orbital_factors => state%orbital_factors
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_paw_response(state%bloch%frames, state%paw_density, state%bloch%weights, &
                                             state%paw_potential, atom_response, cell_response, reduced_k_response, &
                                             paw_response, dw_all, orbital_factors)
         ELSE
            CALL qs_upf_inverse_paw_response([state%frame], state%paw_density, [1.0_dp], &
                                             state%paw_potential, atom_response, cell_response, reduced_k_response, &
                                             paw_response, dw_all, orbital_factors)
         END IF
         response = response + paw_response
      END IF
      IF (ALLOCATED(state%gth_paw_core)) THEN
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL gth_paw_core_energy(ks_env, state, state%bloch%frames(1), foreign_energy, foreign_response, &
                                     atom_response, cell_response)
         ELSE
            CALL gth_paw_core_energy(ks_env, state, state%frame, foreign_energy, foreign_response, &
                                     atom_response, cell_response)
         END IF
         response = response + foreign_response
      END IF
      IF (PRESENT(coefficients_response)) CALL MOVE_ALLOC(dw_all, coefficients_response)
      response = response + metric_response
      CALL zero%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
      CALL timestop(timing_handle)
   END SUBROUTINE qs_upf_inverse_scf_response

! **************************************************************************************************
!> \brief Differentiate the native DIRECT Gaussian density map and its unit-potential metric.
!>        Native grid kernels supply the field derivatives. Include the integration measure and
!>        the explicit local-potential response before subtracting the normalization constraint.
!> \param ks_env Native owner of the same full Gaussian task lists used during SCF.
!> \param state Prepared DIRECT state with separate Gaussian and original augmentation maps.
!> \param density Accepted spin occupations, without k-point weights.
!> \param weighted Matching energy-weighted occupations, without k-point weights.
!> \param ionic_local Local UPF potential shared across spin channels.
!> \param ionic_response Derivative of the local UPF potential on the moving grid.
!> \param vdensity Folded density potential, including the spectral gradient adjoint.
!> \param vgradient Must be zero because native integration consumes the folded scalar potential.
!> \param vtau Potential conjugate to Gaussian kinetic density.
!> \param strain Physical deformation gradient of the cell.
!> \param relative_motion Atomic displacement relative to the moving fractional grid.
!> \param response Gaussian local and XC response, without the metric constraint.
!> \param metric_response Signed Gaussian normalization response.
! **************************************************************************************************
   SUBROUTINE native_grid_response(ks_env, state, density, weighted, ionic_local, ionic_response, &
                                   vdensity, vgradient, vtau, strain, relative_motion, response, metric_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :), weighted(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: ionic_local, ionic_response, vdensity, &
                                                            vgradient(3), vtau
      REAL(dp), INTENT(IN)                               :: strain(3, 3), relative_motion(:, :)
      REAL(dp), INTENT(OUT)                              :: response, metric_response

      COMPLEX(dp), ALLOCATABLE                           :: operators(:, :, :)
      INTEGER                                            :: active_tau, axis, ik
      REAL(dp)                                           :: energy, trace_strain, virial(3, 3)
      REAL(dp), ALLOCATABLE                              :: forces(:, :)
      TYPE(pw_r3d_rs_type)                               :: potential

      CPASSERT(state%native_gaussian)
      DO axis = 1, 3
         CPASSERT(ALL(vgradient(axis)%array == 0.0_dp))
      END DO
      CPASSERT(ASSOCIATED(ionic_local%pw_grid, vdensity%pw_grid))
      CALL potential%create(vdensity%pw_grid)
      potential%array = ionic_local%array + vdensity%array
      ALLOCATE (forces(3, SIZE(relative_motion, 2)))
      ALLOCATE (operators, MOLD=state%gaussian_kinetic)
      trace_strain = strain(1, 1) + strain(2, 2) + strain(3, 3)
      CALL qs_upf_inverse_background_geometry(state%gaussian, matrix=density, potential=potential, &
                                              forces=forces, virial=virial, ks_env=ks_env)
      CALL qs_upf_inverse_background_operator(state%gaussian, state%gaussian%potential, operators)
      energy = 0.0_dp
      DO ik = 1, SIZE(state%gaussian%weights)
         energy = energy + state%gaussian%weights(ik)*REAL(SUM(density(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      response = -SUM(forces*relative_motion) - SUM(virial*strain) + trace_strain*energy
      CALL qs_upf_inverse_background_integrate(state%gaussian, potential=ionic_response, &
                                               ao_operators=operators, ks_env=ks_env)
      DO ik = 1, SIZE(state%gaussian%weights)
         response = response + state%gaussian%weights(ik)*REAL(SUM(density(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      active_tau = MERGE(1, 0, ANY(vtau%array /= 0.0_dp))
      CALL state%gaussian%comm%max(active_tau)
      IF (active_tau /= 0) THEN
         CALL qs_upf_inverse_background_geometry(state%gaussian, matrix=density, potential=vtau, &
                                                 forces=forces, virial=virial, kinetic=.TRUE., ks_env=ks_env)
         CALL qs_upf_inverse_background_operator(state%gaussian, state%gaussian%potential, operators)
         energy = 0.0_dp
         DO ik = 1, SIZE(state%gaussian%weights)
            energy = energy + state%gaussian%weights(ik)*REAL(SUM(density(:, :, ik)*CONJG(operators(:, :, ik))), dp)
         END DO
         response = response - SUM(forces*relative_motion) - SUM(virial*strain) + trace_strain*energy
      END IF
      potential%array = 1.0_dp
      CALL qs_upf_inverse_background_geometry(state%gaussian, matrix=weighted, potential=potential, &
                                              forces=forces, virial=virial, ks_env=ks_env)
      CALL qs_upf_inverse_background_operator(state%gaussian, state%gaussian%potential, operators)
      energy = 0.0_dp
      DO ik = 1, SIZE(state%gaussian%weights)
         energy = energy + state%gaussian%weights(ik)*REAL(SUM(weighted(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      metric_response = SUM(forces*relative_motion) + SUM(virial*strain) - trace_strain*energy
      CALL potential%release()
   END SUBROUTINE native_grid_response

! **************************************************************************************************
!> \brief Original short-range ionic potential and its optional fixed-fractional-row response.
!>        The same Fourier-to-real projection is used for the core operator and its derivative.
!> \param ks_env Native kind mapping and prepared original UPF radial potentials.
!> \param grid Native physical-cell grid.
!> \param positions Cartesian centers at the current inverse geometry.
!> \param local_r Allocated unweighted scalar potential, overwritten.
!> \param local_response Optional allocated response, including the inverse-volume derivative.
!> \param atom_response Required with local_response, Cartesian center displacements.
!> \param strain Required with local_response, cell_response times inverse cell.
! **************************************************************************************************
   SUBROUTINE local_potential(ks_env, grid, positions, local_r, local_response, atom_response, strain)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_grid_type), POINTER                        :: grid
      REAL(dp), INTENT(IN)                               :: positions(:, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: local_r
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: local_response
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), strain(3, 3)

      COMPLEX(dp), ALLOCATABLE                           :: center_derivative(:, :), ionic_g(:), &
                                                            reciprocal_derivative(:, :)
      INTEGER                                            :: atom, axis, ikind, ng
      REAL(dp)                                           :: volume_response
      REAL(dp), ALLOCATABLE                              :: g_response(:, :)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_c1d_gs_type)                               :: local_g, response_g
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      CPASSERT(ALL(SHAPE(positions) == [3, SIZE(atoms)]))
      CPASSERT(ASSOCIATED(local_r%pw_grid, grid))
      CALL local_g%create(grid)
      ng = SIZE(local_g%array)
      ALLOCATE (ionic_g(ng))
      local_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(local_response)) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(strain))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(positions)))
         CPASSERT(ASSOCIATED(local_response%pw_grid, grid))
         CALL response_g%create(grid)
         response_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
         ALLOCATE (center_derivative(3, ng), reciprocal_derivative(3, ng), g_response(3, ng))
         g_response(:, :) = -MATMUL(TRANSPOSE(strain), grid%g)
         volume_response = strain(1, 1) + strain(2, 2) + strain(3, 3)
      END IF
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
         ASSOCIATE (potential => kinds(ikind)%sgp_potential)
            IF (potential%upf_local%radial%degree < 0) THEN
               CALL upf_local_init(potential%upf_data, potential%alpha_core_charge, 0, potential%upf_local)
            END IF
            CALL upf_local_prepare_fourier(potential%upf_local, grid%g)
            IF (PRESENT(local_response)) THEN
               CALL upf_local_fourier(potential%upf_local, grid%g, positions(:, atom), grid%vol, ionic_g, &
                                      center_derivative, reciprocal_derivative)
               response_g%array = response_g%array - volume_response*ionic_g
               DO axis = 1, 3
                  response_g%array = response_g%array + atom_response(axis, atom)*center_derivative(axis, :) + &
                                     g_response(axis, :)*reciprocal_derivative(axis, :)
               END DO
            ELSE
               CALL upf_local_fourier(potential%upf_local, grid%g, positions(:, atom), grid%vol, ionic_g)
            END IF
         END ASSOCIATE
         local_g%array = local_g%array + ionic_g
      END DO
      CALL pw_transfer(local_g, local_r)
      IF (PRESENT(local_response)) THEN
         CALL pw_transfer(response_g, local_response)
         CALL response_g%release()
      END IF
      CALL local_g%release()
   END SUBROUTINE local_potential

! **************************************************************************************************
!> \brief Reject a stale inverse geometry instead of mixing it with rebuilt Gaussian operators.
!> \param ks_env ...
!> \param state ...
! **************************************************************************************************
   SUBROUTINE check_geometry(ks_env, state)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state

      INTEGER                                            :: atom
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: atoms(:)

      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms)
      CPASSERT(state%enabled)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(cell%hmat == state%bloch%frames(1)%ao%cell))
         DO atom = 1, SIZE(atoms)
            IF (.NOT. (ALL(atoms(atom)%r == state%bloch%frames(1)%ao%positions(:, atom)))) THEN
               CPABORT("Atomic positions changed after grid construction")
            END IF
         END DO
      ELSE
         CPASSERT(ALL(cell%hmat == state%frame%ao%cell))
         DO atom = 1, SIZE(atoms)
            CPASSERT(ALL(atoms(atom)%r == state%frame%ao%positions(:, atom)))
         END DO
      END IF
   END SUBROUTINE check_geometry

! **************************************************************************************************
!> \brief Verify that the Gamma operator can be stored in the real native KS representation.
!> \param state ...
!> \param real_part ...
!> \param imaginary ...
! **************************************************************************************************
   SUBROUTINE check_real(state, real_part, imaginary)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_type), INTENT(IN)                       :: real_part, imaginary

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :)
      REAL(dp)                                           :: defect, tolerance

      CALL qs_upf_inverse_matrix_gather(state%frame%ao, real_part, dense, imaginary)
      defect = MAXVAL(ABS(AIMAG(dense)))
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(dense)))
      CPASSERT(defect <= tolerance)
   END SUBROUTINE check_real

! **************************************************************************************************
!> \brief Install spin-free complete Bloch operators through the direct native provider.
!> \param state ...
!> \param source Image-indexed source identity, not physical matrix values.
!> \param slot ...
!> \param dense ...
! **************************************************************************************************
   SUBROUTINE register_bloch(state, source, slot, dense)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: slot
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: reduced(:, :, :)
      INTEGER                                            :: col, ik, local, row
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(SIZE(source, 1) == 1)
      CALL kpoint_star_operator(state%bloch%star, dense, reduced)
      ALLOCATE (native(SIZE(state%bloch%kpoints%kp_env), 1))
      DO local = 1, SIZE(native, 1)
         ik = state%bloch%kp_range(1) + local - 1
         layout => state%bloch%kpoints%kp_env(local)%density_struct
         CALL cp_cfm_create(native(local, 1), layout)
         native(local, 1)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
         DO col = 1, SIZE(layout%col_indices)
            DO row = 1, SIZE(layout%row_indices)
               native(local, 1)%local_data(row, col) = reduced(layout%row_indices(row), layout%col_indices(col), ik)
            END DO
         END DO
      END DO
      CALL kpoint_operator_set_native(state%bloch%kpoints, source, slot, native)
      DO local = 1, SIZE(native, 1)
         CALL cp_cfm_release(native(local, 1))
      END DO
   END SUBROUTINE register_bloch

! **************************************************************************************************
!> \brief Refresh the complete spin-resolved native KS provider after folding Hartree/XC.
!> \param state ...
!> \param source ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE register_bloch_spin(state, source, symmetrize_guess)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: reduced(:, :, :)
      INTEGER                                            :: col, ik, local, row, spin
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(SIZE(source, 1) == SIZE(state%ks_k, 4))
      ALLOCATE (native(SIZE(state%bloch%kpoints%kp_env), SIZE(source, 1)))
      DO spin = 1, SIZE(source, 1)
         CALL kpoint_star_operator(state%bloch%star, state%ks_k(:, :, :, spin), reduced)
         DO local = 1, SIZE(native, 1)
            ik = state%bloch%kp_range(1) + local - 1
            IF (PRESENT(symmetrize_guess)) THEN
               IF (symmetrize_guess) CALL kpoint_star_symmetrize_guess(state%bloch%star, ik, reduced(:, :, ik))
            END IF
            layout => state%bloch%kpoints%kp_env(local)%density_struct
            CALL cp_cfm_create(native(local, spin), layout)
            native(local, spin)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
            DO col = 1, SIZE(layout%col_indices)
               DO row = 1, SIZE(layout%row_indices)
                  native(local, spin)%local_data(row, col) = &
                     reduced(layout%row_indices(row), layout%col_indices(col), ik)
               END DO
            END DO
         END DO
      END DO
      CALL kpoint_operator_set_native(state%bloch%kpoints, source, kpoint_slot_ks, native)
      DO spin = 1, SIZE(native, 2)
         DO local = 1, SIZE(native, 1)
            CALL cp_cfm_release(native(local, spin))
         END DO
      END DO
   END SUBROUTINE register_bloch_spin

! **************************************************************************************************
!> \brief Original GTH valence operators, including the physical PAW reconstruction and local density.
!>        The PAW projection uses the defining inverse integration rule. Retain its computed
!>        B-C*W value and complete response, without assuming equality to stored W.
!> \param ks_env Native environment with original kinds and atoms.
!> \param state Accepted inverse state and fixed-core data.
!> \param frame Defining inverse map.
!> \param OPERATOR Optional accumulated valence operator.
!> \param response Optional complete operator response.
!> \param coefficients_response Defining reconstruction-coefficient response.
!> \param atom_response Atomic motion.
!> \param cell_response Lattice motion.
!> \param reduced_k_response Reduced Bloch-vector motion.
! **************************************************************************************************
   SUBROUTINE gth_core_operator(ks_env, state, frame, OPERATOR, response, coefficients_response, &
                                atom_response, cell_response, reduced_k_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      COMPLEX(dp), INTENT(INOUT), OPTIONAL               :: OPERATOR(:, :), response(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)

      COMPLEX(dp), ALLOCATABLE                           :: projection(:, :), &
                                                            projection_response(:, :)
      INTEGER                                            :: info
      REAL(dp)                                           :: cell_inverse(3, 3), strain(3, 3), &
                                                            trace_strain
      REAL(dp), ALLOCATABLE                              :: points_response(:, :), &
                                                            weights_response(:)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      IF (.NOT. ALLOCATED(state%gth_paw_core)) THEN
         CALL qs_upf_inverse_gth_nonlocal(frame%ao, kinds, atoms, OPERATOR, response, coefficients_response, &
                                          atom_response, cell_response, reduced_k_response)
         RETURN
      END IF
      ALLOCATE (projection, MOLD=frame%ao%coefficients)
      IF (PRESENT(response)) THEN
         CPASSERT(PRESENT(coefficients_response))
         CPASSERT(PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response))
         CPASSERT(PRESENT(reduced_k_response))
         ALLOCATE (projection_response, MOLD=projection)
         IF (.NOT. frame%ao%atom_local) THEN
            cell_inverse = frame%ao%cell
            CALL invmat(cell_inverse, info)
            CPASSERT(info == 0)
            strain = MATMUL(cell_response, cell_inverse)
            trace_strain = strain(1, 1) + strain(2, 2) + strain(3, 3)
            ALLOCATE (points_response, SOURCE=MATMUL(strain, frame%ao%points))
            ALLOCATE (weights_response, SOURCE=trace_strain*frame%ao%weights)
            CALL qs_upf_inverse_soft_projectors(frame%ao, kinds, projection, projection_response, &
                                                coefficients_response, points_response, atom_response, &
                                                cell_response, reduced_k_response, weights_response)
         ELSE
            CALL qs_upf_inverse_soft_projectors(frame%ao, kinds, projection, projection_response, &
                                                coefficients_response, atom_response=atom_response, &
                                                cell_response=cell_response, reduced_k_response=reduced_k_response)
         END IF
         CALL qs_upf_inverse_gth_nonlocal(frame%ao, kinds, atoms, OPERATOR, response, coefficients_response, &
                                          atom_response, cell_response, reduced_k_response, projection, projection_response)
         CALL qs_upf_inverse_gth_local_paw(frame%ao, kinds, atoms, state%paw, OPERATOR=OPERATOR, response=response, &
                                           coefficients_response=coefficients_response, atom_response=atom_response, &
                                           cell_response=cell_response)
      ELSE
         CALL qs_upf_inverse_soft_projectors(frame%ao, kinds, projection)
         CALL qs_upf_inverse_gth_nonlocal(frame%ao, kinds, atoms, OPERATOR=OPERATOR, paw_projections=projection)
         CALL qs_upf_inverse_gth_local_paw(frame%ao, kinds, atoms, state%paw, OPERATOR=OPERATOR)
      END IF
   END SUBROUTINE gth_core_operator

! **************************************************************************************************
!> \brief Foreign local and nonlocal frozen-core expectations, counted once outside spin/k loops.
!> \param ks_env Native environment with original kinds and atoms.
!> \param state Accepted inverse state and fixed-core data.
!> \param frame Defining inverse map.
!> \param energy Original foreign-field frozen-core energy.
!> \param response Optional complete energy response.
!> \param atom_response Atomic motion.
!> \param cell_response Lattice motion.
! **************************************************************************************************
   SUBROUTINE gth_paw_core_energy(ks_env, state, frame, energy, response, atom_response, cell_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      REAL(dp), INTENT(OUT)                              :: energy
      REAL(dp), INTENT(OUT), OPTIONAL                    :: response
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)

      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      energy = 0.0_dp
      IF (PRESENT(response)) response = 0.0_dp
      IF (.NOT. ALLOCATED(state%gth_paw_core)) RETURN
      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      CALL qs_upf_inverse_gth_local_paw(frame%ao, kinds, atoms, state%paw, core_energy=energy, core_response=response, &
                                        atom_response=atom_response, cell_response=cell_response)
      CALL qs_upf_inverse_gth_core_nonlocal(frame%ao, kinds, atoms, state%gth_paw_core, energy, response, &
                                            atom_response, cell_response)
   END SUBROUTINE gth_paw_core_energy

! **************************************************************************************************
!> \brief Native Gaussian kinetic energy plus the exact finite atomic reconstruction correction.
!>        The original density quadrature continues to define the installed charge metric.
!> \param state Native Gaussian kinetic operators captured before the inverse core replaced them.
!> \param frame Prepared inverse at the current geometry and k point.
!> \param kinds Native atom quadratures.
!> \param ik Global k-point index in the captured native Gaussian operators.
!> \param matrix New complete transformed kinetic operator.
! **************************************************************************************************
   SUBROUTINE atomic_kinetic(state, frame, kinds, ik, matrix)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      INTEGER, INTENT(IN)                                :: ik
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: matrix(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: metric(:, :)

      CPASSERT(ALLOCATED(state%gaussian_kinetic))
      CALL qs_upf_inverse_atomic_operators(frame%ao, frame%ao%radial_q, matrix, metric, kinds=kinds)
      matrix(:, :) = matrix + state%gaussian_kinetic(:, :, ik)
      ! Cancellation between radial terms can amplify roundoff before scattering.
      matrix(:, :) = 0.5_dp*(matrix + CONJG(TRANSPOSE(matrix)))
   END SUBROUTINE atomic_kinetic

! **************************************************************************************************
!> \brief Build fixed original core/kinetic Bloch operators on the native physical-cell grid.
!> \param ks_env ...
!> \param state ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE core_bloch(ks_env, state, symmetrize_guess)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: gaussian_local(:, :, :), &
                                                            gth_operator(:, :, :), &
                                                            gth_residual(:, :), matrix(:, :)
      INTEGER                                            :: axis, ik, n, nk, spin
      REAL(dp)                                           :: fixed_core
      TYPE(dbcsr_p_type), POINTER                        :: kinetic(:, :), source(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: gth_r, local_r, unit_tau, zero, zeros(3)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL check_geometry(ks_env, state)
      CALL get_ks_env(ks_env, dft_control=control, pw_env=pw_env, kinetic_kp=kinetic, matrix_ks_kp=source, &
                      qs_kind_set=kinds, particle_set=atoms)
      ! KS storage is recreated after the core step when the AO structure changes.
      ! Do not retain an operator provider tied to that released source identity.
      IF (.NOT. ASSOCIATED(source)) THEN
         CALL kpoint_native_operator_clear(state%bloch%kpoints%native_operators(kpoint_slot_ks))
      END IF
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      grid => pool%pw_grid
      CALL local_r%create(grid)
      CALL zero%create(grid)
      CALL unit_tau%create(grid)
      zero%array = 0.0_dp
      unit_tau%array = 1.0_dp
      IF (ALLOCATED(state%gaussian_kinetic)) unit_tau%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      CALL local_potential(ks_env, grid, state%bloch%frames(1)%ao%positions, local_r)
      IF (state%native_gaussian) THEN
         ALLOCATE (gaussian_local, MOLD=state%gaussian_kinetic)
         CALL qs_upf_inverse_background_integrate(state%gaussian, potential=local_r, &
                                                  ao_operators=gaussian_local, ks_env=ks_env)
      END IF
      IF (state%native_gth_local) THEN
         ALLOCATE (gth_operator(state%gaussian%nao, state%gaussian%nao, SIZE(state%gaussian%weights)))
         CALL qs_upf_inverse_gth_local_matrix(ks_env, state%gaussian, gth_operator)
         CALL gth_r%create(grid)
         CALL qs_upf_inverse_gth_local_field(ks_env, state%bloch%frames(1), gth_r)
      END IF
      n = state%bloch%nao
      nk = SIZE(state%bloch%weights)
      IF (.NOT. ALLOCATED(state%core_k)) THEN
         ALLOCATE (state%core_k(n, n, nk), state%kinetic_k(n, n, nk), state%ks_k(n, n, nk, control%nspins))
      END IF
      CALL gth_paw_core_energy(ks_env, state, state%bloch%frames(1), fixed_core)
      state%gth_paw_energy = fixed_core
      DO ik = 1, nk
         IF (ALLOCATED(state%gaussian_kinetic)) THEN
            CALL atomic_kinetic(state, state%bloch%frames(ik), kinds, ik, matrix)
         ELSE
            CALL qs_upf_inverse_grid_integrate_dense(state%bloch%frames(ik), zero, zeros, unit_tau, matrix)
         END IF
         state%kinetic_k(:, :, ik) = matrix
         CALL qs_upf_inverse_grid_integrate_dense(state%bloch%frames(ik), local_r, zeros, unit_tau, matrix, &
                                                  projector_operator=state%bloch%frames(ik)%ao%dion, &
                                                  augmentation=state%bloch%augmentation, fourier_charge=.TRUE., &
                                                  orbital_fields=.NOT. state%native_gaussian)
         CALL gth_core_operator(ks_env, state, state%bloch%frames(ik), OPERATOR=matrix)
         IF (state%native_gth_local) THEN
            CALL qs_upf_inverse_gth_local_residual(state%bloch%frames(ik), state%bloch%augmentation, gth_r, &
                                                   .NOT. state%native_gaussian, OPERATOR=gth_residual)
            matrix(:, :) = matrix + gth_operator(:, :, ik) + gth_residual
         END IF
         state%core_k(:, :, ik) = matrix
         IF (state%native_gaussian) state%core_k(:, :, ik) = state%core_k(:, :, ik) + gaussian_local(:, :, ik)
         IF (ALLOCATED(state%gaussian_kinetic)) THEN
            state%core_k(:, :, ik) = state%core_k(:, :, ik) + state%kinetic_k(:, :, ik)
         END IF
      END DO
      DO spin = 1, SIZE(state%ks_k, 4)
         state%ks_k(:, :, :, spin) = state%core_k
      END DO
      CALL register_bloch(state, kinetic, kpoint_slot_t, state%kinetic_k)
      IF (ASSOCIATED(source)) CALL register_bloch_spin(state, source, symmetrize_guess)
      IF (state%native_gth_local) CALL gth_r%release()
      CALL local_r%release()
      CALL zero%release()
      CALL unit_tau%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE core_bloch

! **************************************************************************************************
!> \brief Trace fixed core and kinetic operators against the same accepted inverse Bloch density.
!> \param ks_env ...
!> \param core ...
!> \param kinetic ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_traces(ks_env, core, kinetic)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(OUT)                              :: core, kinetic

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :), representative(:, :)
      INTEGER                                            :: ik, rep, spin
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CPASSERT(ASSOCIATED(state%bloch%kpoints))
      core = 0.0_dp
      kinetic = 0.0_dp
      ALLOCATE (density(state%bloch%nao, state%bloch%nao))
      DO spin = 1, SIZE(state%bloch%kpoints%native_density, 2)
         DO rep = 1, state%bloch%kpoints%nkp
            CALL qs_upf_inverse_kpoints_density_representative(state%bloch, spin, rep, representative)
            DO ik = 1, SIZE(state%bloch%weights)
               IF (state%bloch%star%representative(ik) /= rep) CYCLE
               CALL kpoint_star_matrix(state%bloch%star, ik, representative, density, .FALSE.)
               core = core + state%bloch%weights(ik)*REAL(SUM(density*TRANSPOSE(state%core_k(:, :, ik))), dp)
               kinetic = kinetic + state%bloch%weights(ik)*REAL(SUM(density*TRANSPOSE(state%kinetic_k(:, :, ik))), dp)
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_scf_traces

! **************************************************************************************************
!> \brief Drop the metric, fields and allocation pattern together before a native geometry rebuild.
!> \param ks_env Native environment. The input kind selection remains available for rebuilding.
!> \param atom_local Optional previous formulation, retained across geometry updates by native SCF.
!> \param was_enabled Optional previous inverse activation status.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_reset(ks_env, atom_local, was_enabled)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      LOGICAL, INTENT(OUT), OPTIONAL                     :: atom_local, was_enabled

      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, upf_inverse=state, uspp=uspp)
      IF (PRESENT(atom_local)) atom_local = .FALSE.
      IF (PRESENT(was_enabled)) was_enabled = .FALSE.
      IF (ASSOCIATED(state)) THEN
         IF (PRESENT(atom_local)) THEN
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               atom_local = state%bloch%frames(1)%ao%atom_local
            ELSE
               atom_local = state%frame%ao%atom_local
            END IF
         END IF
         IF (PRESENT(was_enabled)) was_enabled = state%enabled
      END IF
      CALL qs_upf_inverse_scf_release(state)
      CALL qs_uspp_release(uspp)
      CALL set_ks_env(ks_env, upf_inverse=state, uspp=uspp)
   END SUBROUTINE qs_upf_inverse_scf_reset

! **************************************************************************************************
!> \brief Activate the scalar inverse USPP representation before allocating SCF matrices.
!>        Image bounds cover the native basis radii and original radial support on the current cell.
!>        A geometry update rebuilds both the charge metric and all density/operator fields.
!>        USPP_METHOD selects soft orbitals, the general inverse, or the nonoverlapping atomic inverse.
!>        DIRECT and INVERSE_1C use native Gaussian kinetic integrals. INVERSE retains intercenter terms.
!> \param ks_env Ordinary Gaussian core and PW environment at the new geometry.
!> \param atom_local Optional explicit formulation. True rejects overlapping original supports.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_initialize(ks_env, atom_local)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local

      INTEGER                                            :: info
      INTEGER, ALLOCATABLE                               :: images(:, :)
      LOGICAL                                            :: use_atomic, use_direct
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms, cell=cell, pw_env=pw_env, dft_control=control)
      CALL get_ks_env(ks_env, uspp=uspp)
      CALL qs_uspp_init(uspp, kinds, atoms)
      CALL set_ks_env(ks_env, uspp=uspp)
      IF (.NOT. ASSOCIATED(uspp)) RETURN
      SELECT CASE (control%qs_control%uspp_method)
      CASE (uspp_method_direct, uspp_method_inverse, uspp_method_inverse_1c)
         use_direct = control%qs_control%uspp_method == uspp_method_direct
         use_atomic = control%qs_control%uspp_method /= uspp_method_inverse
      CASE DEFAULT
         CPABORT("Unknown USPP orbital representation")
      END SELECT
      IF (PRESENT(atom_local)) use_atomic = atom_local
      IF (use_direct) use_atomic = .TRUE.
      IF (control%qs_control%gapw .AND. ANY(cell%perd == 0)) THEN
         CALL pw_env_get(pw_env, poisson_env=poisson)
         IF (poisson%parameters%solver /= pw_poisson_analytic .AND. &
             .NOT. (poisson%parameters%solver == pw_poisson_mt .AND. &
                    (COUNT(cell%perd == 1) == 0 .OR. COUNT(cell%perd == 1) == 2))) THEN
            CPABORT("Inverse GAPW supports analytic Poisson or isolated/slab MT")
         END IF
      END IF
      CALL qs_upf_inverse_basis_images(ks_env, images, direct=use_direct)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      CALL qs_upf_inverse_scf_prepare(ks_env, pool%pw_grid, images, info, use_atomic, use_direct)
      IF (info == -2) THEN
         CPABORT("INVERSE_1C regions overlap. Use USPP_METHOD INVERSE for this geometry")
      END IF
      IF (info /= 0) CPABORT("UPF orbital reconstruction is singular or ill-conditioned")
   END SUBROUTINE qs_upf_inverse_scf_initialize

END MODULE qs_upf_inverse_scf

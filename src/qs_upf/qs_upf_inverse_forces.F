!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Native forces and virial from the stationary inverse USPP density and metric responses.
!>        Ionic/core forces and explicit Poisson/XC virial terms retain their native consumers.
! **************************************************************************************************
MODULE qs_upf_inverse_forces
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE mt_util,                         ONLY: MT0D,&
                                              MT2D
   USE particle_types,                  ONLY: particle_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_integral_ab
   USE pw_poisson_types,                ONLY: ANALYTIC0D,&
                                              ANALYTIC1D,&
                                              ANALYTIC2D,&
                                              pw_poisson_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_efield_local,                 ONLY: qs_efield_upf_evaluate
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_external_potential,           ONLY: external_upf_potential
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_upf_inverse_background,       ONLY: qs_upf_inverse_background_gaussian_geometry,&
                                              qs_upf_inverse_background_geometry
   USE qs_upf_inverse_coulomb,          ONLY: qs_upf_inverse_coulomb_metric_geometry,&
                                              qs_upf_inverse_coulomb_pair_geometry,&
                                              qs_upf_inverse_coulomb_response
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_matrix_gather
   USE qs_upf_inverse_gth_local,        ONLY: qs_upf_inverse_gth_local_geometry
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_density
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_response
   USE qs_upf_inverse_scf_xc,           ONLY: qs_upf_inverse_scf_xc_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_force

CONTAINS

! **************************************************************************************************
!> \brief Add the stationary inverse electronic gradients to the native force and virial arrays.
!>        Replicated contractions contribute on one global rank, before the native final reduction.
!>        Remove the folded-potential operator measure before adding native functional volume terms.
!> \param qs_env Native converged environment with prepared P and energy-weighted W.
!> \param potential Folded native spin potentials, including their native dvol factor.
!> \param kinetic_potential Optional unweighted native spin potentials conjugate to augmented tau.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_force(qs_env, potential, kinetic_potential)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential(:)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic_potential(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_upf_inverse_force'

      COMPLEX(dp), ALLOCATABLE :: coefficients_response(:, :, :), spin_density(:, :, :, :), &
         total_density(:, :, :), total_weighted(:, :, :)
      INTEGER                                            :: atom, axis, index, kind, nk, nspin, &
                                                            other, spin, timing_handle
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      LOGICAL                                            :: analytical_stress, complete_coulomb
      REAL(dp) :: cell_response(3, 3), coulomb_cell_gradient(3, 3), coulomb_source_virial(3, 3), &
         external_energy, external_response, field_measure, metric_cell_gradient(3, 3), &
         metric_response, native_virial(3, 3), response, source_virial(3, 3), strain(3, 3), &
         work_virial(3, 3), xc_response
      REAL(dp), ALLOCATABLE :: atom_response(:, :), coulomb_atom_gradient(:, :), &
         coulomb_source_forces(:, :), metric_atom_gradient(:, :), native_gradients(:, :), &
         positions(:, :), reduced_k_response(:, :), source_forces(:, :), work_forces(:, :)
      TYPE(atomic_kind_type), POINTER                    :: atomic_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: vdensity(:), vgradient(:, :), vtau(:)
      TYPE(pw_r3d_rs_type), POINTER                      :: density(:), kinetic_density(:)
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, timing_handle)
      CALL get_qs_env(qs_env, ks_env=ks_env, rho=rho, force=force, cell=cell, virial=virial, &
                      particle_set=atoms, atomic_kind_set=atomic_kinds, para_env=para_env)
      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state) .AND. ASSOCIATED(force))
      analytical_stress = virial%pv_availability .AND. .NOT. virial%pv_numer
      complete_coulomb = ASSOCIATED(state%coulomb)
      CALL get_atomic_kind_set(atomic_kinds, atom_of_kind=atom_of_kind, kind_of=kind_of)
      nspin = SIZE(potential)
      IF (PRESENT(kinetic_potential)) THEN
         CPASSERT(SIZE(kinetic_potential) == nspin)
         CPASSERT(ALLOCATED(state%kinetic_cache))
      END IF
      nk = 1
      IF (ASSOCIATED(state%bloch%kpoints)) nk = SIZE(state%bloch%weights)
      ALLOCATE (atom_response(3, SIZE(atoms)), positions(3, SIZE(atoms)), reduced_k_response(3, nk), &
                native_gradients(3, SIZE(atoms)), work_forces(3, SIZE(atoms)), &
                vdensity(nspin), vgradient(3, nspin), vtau(nspin))
      reduced_k_response = 0.0_dp
      DO atom = 1, SIZE(atoms)
         positions(:, atom) = atoms(atom)%r
      END DO
      DO spin = 1, nspin
         CALL vdensity(spin)%create(potential(spin)%pw_grid)
         vdensity(spin)%array = potential(spin)%array/potential(spin)%pw_grid%dvol
         CALL vtau(spin)%create(potential(spin)%pw_grid)
         vtau(spin)%array = 0.0_dp
         IF (PRESENT(kinetic_potential)) THEN
            IF (.NOT. (ASSOCIATED(kinetic_potential(spin)%pw_grid, potential(spin)%pw_grid))) THEN
               CPABORT("Incompatible kinetic potential grid")
            END IF
            vtau(spin)%array = kinetic_potential(spin)%array
         END IF
         DO axis = 1, 3
            CALL vgradient(axis, spin)%create(potential(spin)%pw_grid)
            vgradient(axis, spin)%array = 0.0_dp
         END DO
      END DO
      IF (complete_coulomb) THEN
         CALL stationary_matrices(ks_env, state, nspin, total_density, total_weighted, spin_density)
         ALLOCATE (metric_atom_gradient(3, SIZE(atoms)))
         CALL qs_upf_inverse_coulomb_metric_geometry(qs_env, state%coulomb, total_weighted, &
                                                     metric_atom_gradient, metric_cell_gradient)
         ALLOCATE (coulomb_atom_gradient(3, SIZE(atoms)), coulomb_source_forces(3, SIZE(atoms)))
         CALL qs_upf_inverse_coulomb_pair_geometry(qs_env, state, state%coulomb, total_density, &
                                                   coulomb_atom_gradient, coulomb_cell_gradient, &
                                                   analytical_stress .AND. ANY(cell%perd /= 0), &
                                                   coulomb_source_forces, coulomb_source_virial)
         ALLOCATE (source_forces(3, SIZE(atoms)))
         source_forces = 0.0_dp
         source_virial = 0.0_dp
         DO spin = 1, nspin
            CALL qs_upf_inverse_background_geometry(state%coulomb%background, qs_env, &
                                                    spin_density(:, :, :, spin), vdensity(spin), &
                                                    work_forces, work_virial)
            source_forces(:, :) = source_forces + work_forces
            source_virial(:, :) = source_virial + work_virial
            IF (PRESENT(kinetic_potential)) THEN
               CALL qs_upf_inverse_background_geometry(state%coulomb%background, qs_env, &
                                                       spin_density(:, :, :, spin), vtau(spin), &
                                                       work_forces, work_virial, kinetic=.TRUE.)
               source_forces(:, :) = source_forces + work_forces
               source_virial(:, :) = source_virial + work_virial
            END IF
         END DO
         DEALLOCATE (spin_density)
      END IF
      ! These ordinary Gaussian terms are linear in the accepted occupations.
      ! All force directions share their Cartesian gradients and affine virial.
      native_gradients = 0.0_dp
      native_virial = 0.0_dp
      IF (ALLOCATED(state%gaussian_kinetic) .OR. state%native_gth_local) THEN
         IF (.NOT. complete_coulomb) CALL stationary_matrices(ks_env, state, nspin, total_density)
         IF (ALLOCATED(state%gaussian_kinetic)) THEN
            CALL qs_upf_inverse_background_gaussian_geometry(state%gaussian, ks_env, total_density, .TRUE., &
                                                             native_gradients, native_virial)
         END IF
         IF (state%native_gth_local) THEN
            CALL qs_upf_inverse_gth_local_geometry(ks_env, state%gaussian, total_density, work_forces, work_virial)
            native_gradients(:, :) = native_gradients + work_forces
            native_virial(:, :) = native_virial + work_virial
         END IF
         IF (.NOT. complete_coulomb) DEALLOCATE (total_density)
      END IF
      DO atom = 1, SIZE(atoms)
         kind = kind_of(atom)
         index = atom_of_kind(atom)
         DO axis = 1, 3
            atom_response = 0.0_dp
            atom_response(axis, atom) = 1.0_dp
            IF (complete_coulomb) THEN
               CALL complete_response(qs_env, ks_env, state, total_density, total_weighted, vgradient, vgradient(1, :), &
                                      atom_response, 0.0_dp*cell%hmat, reduced_k_response, response, metric_response, &
                                      coefficients_response, pair_geometry_response=coulomb_atom_gradient(axis, atom), &
                                      metric_background_response=metric_atom_gradient(axis, atom), &
                                      source_forces=coulomb_source_forces, source_virial=coulomb_source_virial)
               response = response - SUM(source_forces*atom_response)
            ELSE
               CALL qs_upf_inverse_scf_response(ks_env, vdensity, vgradient, vtau, atom_response, &
                                                0.0_dp*cell%hmat, reduced_k_response, response, metric_response, &
                                                coefficients_response)
            END IF
            CALL qs_upf_inverse_scf_xc_response(ks_env, atom_response, 0.0_dp*cell%hmat, reduced_k_response, &
                                                xc_response, coefficients_response)
            response = response + xc_response + native_gradients(axis, atom)
            CALL external_upf_potential(qs_env, external_energy, response=external_response, &
                           atom_response=atom_response, cell_response=0.0_dp*cell%hmat, coefficients_response=coefficients_response)
            response = response + external_response
            CALL qs_efield_upf_evaluate(qs_env, external_energy, response=external_response, &
                           atom_response=atom_response, cell_response=0.0_dp*cell%hmat, coefficients_response=coefficients_response)
            response = response + external_response
            IF (para_env%is_source()) THEN
               force(kind)%all_potential(axis, index) = force(kind)%all_potential(axis, index) + response - metric_response
               force(kind)%overlap(axis, index) = force(kind)%overlap(axis, index) + metric_response
            END IF
         END DO
      END DO
      IF (analytical_stress) THEN
         IF (ANY(cell%perd == 0) .AND. .NOT. complete_coulomb) THEN
            CALL get_qs_env(qs_env, pw_env=pw_env)
            CALL pw_env_get(pw_env, poisson_env=poisson)
            CPASSERT(ALL(poisson%parameters%periodic == cell%perd))
            SELECT CASE (poisson%green_fft%method)
            CASE (ANALYTIC0D, ANALYTIC1D, ANALYTIC2D, MT0D, MT2D)
            CASE DEFAULT
               CPABORT("Poisson solver lacks inverse nonperiodic stress")
            END SELECT
         END IF
         CALL qs_rho_get(rho, rho_r=density, tau_r=kinetic_density)
         CPASSERT(SIZE(density) == nspin)
         field_measure = 0.0_dp
         DO spin = 1, nspin
            field_measure = field_measure + pw_integral_ab(vdensity(spin), density(spin))
            IF (PRESENT(kinetic_potential)) THEN
               CPASSERT(ASSOCIATED(kinetic_density))
               field_measure = field_measure + pw_integral_ab(vtau(spin), kinetic_density(spin))
            END IF
         END DO
         DO axis = 1, 3
            IF (cell%perd(axis) == 0) CYCLE
            DO other = 1, axis
               IF (cell%perd(other) == 0) CYCLE
               strain = 0.0_dp
               ! The reported virial is symmetric. A half shear gives the mean of both responses.
               strain(axis, other) = 0.5_dp
               strain(other, axis) = strain(other, axis) + 0.5_dp
               atom_response(:, :) = MATMUL(strain, positions)
               cell_response = MATMUL(strain, cell%hmat)
               IF (complete_coulomb) THEN
                  CALL complete_response(qs_env, ks_env, state, total_density, total_weighted, vgradient, vgradient(1, :), &
                                         atom_response, cell_response, reduced_k_response, response, metric_response, &
                                         coefficients_response, pair_geometry_response= &
                                         SUM(coulomb_atom_gradient*atom_response) + SUM(coulomb_cell_gradient*cell_response), &
                                         metric_background_response= &
                                         SUM(metric_atom_gradient*atom_response) + SUM(metric_cell_gradient*cell_response), &
                                         source_forces=coulomb_source_forces, source_virial=coulomb_source_virial)
                  ! The folded XC source has fixed fractional rows. Native XC owns its explicit measure.
                  response = response - SUM(source_virial*strain)
               ELSE
                  CALL qs_upf_inverse_scf_response(ks_env, vdensity, vgradient, vtau, atom_response, &
                                                   cell_response, reduced_k_response, response, metric_response, &
                                                   coefficients_response)
               END IF
               CALL qs_upf_inverse_scf_xc_response(ks_env, atom_response, cell_response, &
                                                   reduced_k_response, xc_response, coefficients_response)
               response = response + xc_response - SUM(native_virial*strain)
               IF (axis == other .AND. .NOT. complete_coulomb) response = response - field_measure
               CALL external_upf_potential(qs_env, external_energy, response=external_response, &
                                           atom_response=atom_response, cell_response=cell_response, &
                                           coefficients_response=coefficients_response)
               response = response + external_response
               CALL qs_efield_upf_evaluate(qs_env, external_energy, response=external_response, &
                                           atom_response=atom_response, cell_response=cell_response, &
                                           coefficients_response=coefficients_response)
               response = response + external_response
               IF (para_env%is_source()) THEN
                  virial%pv_virial(axis, other) = virial%pv_virial(axis, other) - response
                  virial%pv_overlap(axis, other) = virial%pv_overlap(axis, other) - metric_response
                  IF (axis /= other) THEN
                     virial%pv_virial(other, axis) = virial%pv_virial(other, axis) - response
                     virial%pv_overlap(other, axis) = virial%pv_overlap(other, axis) - metric_response
                  END IF
               END IF
            END DO
         END DO
      END IF
      DO spin = 1, nspin
         CALL vdensity(spin)%release()
         CALL vtau(spin)%release()
         DO axis = 1, 3
            CALL vgradient(axis, spin)%release()
         END DO
      END DO
      CALL timestop(timing_handle)
   END SUBROUTINE qs_upf_inverse_force

! **************************************************************************************************
!> \brief Accepted and optionally energy-weighted densities in the inverse's global k order.
!> \param ks_env Native converged density and energy-weighted density owners.
!> \param state Defining inverse frames.
!> \param nspin Number of native spin channels.
!> \param density New Hermitian occupation matrices, without mesh weights.
!> \param weighted Optional new Hermitian energy-weighted matrices, without mesh weights.
!> \param spin_density Optional occupations retained separately for each XC spin source.
! **************************************************************************************************
   SUBROUTINE stationary_matrices(ks_env, state, nspin, density, weighted, spin_density)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      INTEGER, INTENT(IN)                                :: nspin
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: density(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: weighted(:, :, :), &
                                                            spin_density(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: component(:, :, :), gamma(:, :)
      INTEGER                                            :: nao, nk, spin
      TYPE(dbcsr_p_type), POINTER                        :: density_gamma(:, :), weighted_gamma(:)
      TYPE(qs_rho_type), POINTER                         :: rho

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         nao = state%bloch%nao
         nk = SIZE(state%bloch%weights)
      ELSE
         nao = SIZE(state%frame%ao%coefficients, 2)
         nk = 1
         CALL get_ks_env(ks_env, rho=rho)
         CALL qs_rho_get(rho, rho_ao_kp=density_gamma)
         CPASSERT(ASSOCIATED(density_gamma))
         CPASSERT(SIZE(density_gamma, 1) == nspin)
         IF (PRESENT(weighted)) THEN
            CALL get_ks_env(ks_env, matrix_w=weighted_gamma)
            CPASSERT(ASSOCIATED(weighted_gamma))
            CPASSERT(SIZE(weighted_gamma) == nspin)
         END IF
         ALLOCATE (component(nao, nao, 1))
      END IF
      ALLOCATE (density(nao, nao, nk), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      IF (PRESENT(weighted)) ALLOCATE (weighted, SOURCE=density)
      IF (PRESENT(spin_density)) ALLOCATE (spin_density(nao, nao, nk, nspin))
      DO spin = 1, nspin
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_density(state%bloch, spin, component)
         ELSE
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, density_gamma(spin, 1)%matrix, gamma)
            component(:, :, 1) = gamma
         END IF
         density(:, :, :) = density + component
         IF (PRESENT(spin_density)) spin_density(:, :, :, spin) = component
         IF (PRESENT(weighted)) THEN
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, component, energy_weighted=.TRUE.)
            ELSE
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, weighted_gamma(spin)%matrix, gamma)
               component(:, :, 1) = gamma
            END IF
            weighted(:, :, :) = weighted + component
         END IF
      END DO
   END SUBROUTINE stationary_matrices

! **************************************************************************************************
!> \brief Core, complete Coulomb and matching metric response of the stationary functional.
!>        The old radial-Q constraint and PW density potential are replaced. XC source and atom
!>        residual responses are added by the caller. Ionic self/overlap corrections remain native.
!> \param qs_env Native owners of the complete Coulomb source.
!> \param ks_env Converged inverse core and energy-weighted density owners.
!> \param state Complete metric, defining inverse and Coulomb source in the same native ordering.
!> \param density Spin-summed Hermitian occupations per global k, without mesh weights.
!> \param weighted Spin-summed Hermitian energy-weighted matrices in the same ordering.
!> \param zeros Zero primitive gradient potentials for the separate inverse core response.
!> \param zero Zero primitive density and tau potentials for that core response.
!> \param atom_response Physical atomic motion.
!> \param cell_response Physical lattice derivative.
!> \param reduced_k_response Fixed reduced k coordinates for force and stress.
!> \param response Core plus complete Coulomb and signed normalization response.
!> \param metric_response Signed complete Pulay contribution, already included in response.
!> \param coefficients_response ...
!> \param pair_geometry_response Explicit residual-kernel geometry contraction at this accepted density.
!> \param metric_background_response Smooth charge-metric derivative at the energy-weighted density.
!> \param source_forces Smooth-source forces prepared at the same accepted density.
!> \param source_virial Corresponding smooth-source virial.
! **************************************************************************************************
   SUBROUTINE complete_response(qs_env, ks_env, state, density, weighted, zeros, zero, atom_response, cell_response, &
                                reduced_k_response, response, metric_response, coefficients_response, pair_geometry_response, &
                                metric_background_response, source_forces, source_virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :), weighted(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: zeros(:, :), zero(:)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response, metric_response
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: coefficients_response(:, :, :)
      REAL(dp), INTENT(IN)                               :: pair_geometry_response, &
                                                            metric_background_response, &
                                                            source_forces(:, :), &
                                                            source_virial(3, 3)

      REAL(dp)                                           :: coulomb_response

      CPASSERT(ALL(reduced_k_response == 0.0_dp))
      CALL qs_upf_inverse_scf_response(ks_env, zero, zeros, zero, atom_response, cell_response, reduced_k_response, &
                                       response, metric_response, coefficients_response, summed_density=density)
      CALL qs_upf_inverse_coulomb_response(qs_env, state, state%coulomb, density, atom_response, cell_response, &
                                           coulomb_response, coefficients_response=coefficients_response, &
                                           pair_geometry_response=pair_geometry_response, &
                                           source_forces=source_forces, source_virial=source_virial, &
                                           metric_matrix=weighted, metric_response=metric_response)
      metric_response = -metric_response - metric_background_response
      response = response + metric_response + coulomb_response
   END SUBROUTINE complete_response

END MODULE qs_upf_inverse_forces

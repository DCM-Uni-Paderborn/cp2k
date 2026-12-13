!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Common point quadratures and semilocal adjoints for inverse UPF basis blocks.
!>        Point rows may be MPI-distributed; each supplied column block is replicated.
!>        Original projector augmentation remains a separate, explicitly supplied operator.
! **************************************************************************************************
MODULE upf_inverse_quadrature
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_comm_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: upf_inverse_pair, upf_inverse_pair_response
   PUBLIC :: upf_inverse_semilocal_pair, upf_inverse_semilocal_response, upf_inverse_smooth_density
   PUBLIC :: upf_inverse_projector_density, upf_inverse_projector_pair
   PUBLIC :: upf_inverse_density_residual, upf_inverse_semilocal_residual, upf_inverse_cross_density

CONTAINS

! **************************************************************************************************
!> \brief Hermitian density congruence, retaining the original projector coordinates.
!>        Check the AO density before removing roundoff from either Hermitian representation.
!>        This is the density contraction adjoint to W^dagger Q W for Hermitian Q.
!> \param coefficients Original projector bras applied to the inverse Gaussian fields.
!> \param ao_density Hermitian AO density, including the caller's occupation convention.
!> \param projector_density Hermitian projector density W P W^dagger.
!> \param comm Optional ownership of projector rows; the result is replicated after reduction.
! **************************************************************************************************
   SUBROUTINE upf_inverse_projector_density(coefficients, ao_density, projector_density, comm)
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :), ao_density(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: projector_density(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :)
      INTEGER                                            :: first, n, nproj, stride

      n = SIZE(coefficients, 2)
      nproj = SIZE(coefficients, 1)
      CPASSERT(ALL(SHAPE(ao_density) == [n, n]))
      CPASSERT(ALL(SHAPE(projector_density) == [nproj, nproj]))
      CALL check_density(ao_density)
      ALLOCATE (density(n, n))
      density(:, :) = 0.5_dp*(ao_density + CONJG(TRANSPOSE(ao_density)))
      first = 1
      stride = 1
      IF (PRESENT(comm)) THEN
         first = comm%mepos + 1
         stride = comm%num_pe
      END IF
      projector_density = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (first <= nproj) THEN
         projector_density(first:nproj:stride, :) = &
            MATMUL(MATMUL(coefficients(first:nproj:stride, :), density), CONJG(TRANSPOSE(coefficients)))
      END IF
      IF (PRESENT(comm)) CALL comm%sum(projector_density)
      projector_density = 0.5_dp*(projector_density + CONJG(TRANSPOSE(projector_density)))
   END SUBROUTINE upf_inverse_projector_density

! **************************************************************************************************
!> \brief Contract left^dagger V right without dropping intercenter projector couplings.
!>        Optional column ownership partitions both matrix products. Empty ranks still reduce.
!> \param left Projector coefficients for the left Gaussian variables.
!> \param potential Original projector operator, which may be rectangular or non-Hermitian.
!> \param right Projector coefficients for the right Gaussian variables.
!> \param integral Replicated Gaussian operator, without occupation or mesh weights.
!> \param comm Optional communicator owning disjoint Gaussian columns.
! **************************************************************************************************
   SUBROUTINE upf_inverse_projector_pair(left, potential, right, integral, comm)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), potential(:, :), right(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      INTEGER                                            :: first, nright, stride

      CPASSERT(ALL(SHAPE(potential) == [SIZE(left, 1), SIZE(right, 1)]))
      CPASSERT(ALL(SHAPE(integral) == [SIZE(left, 2), SIZE(right, 2)]))
      first = 1
      stride = 1
      IF (PRESENT(comm)) THEN
         first = comm%mepos + 1
         stride = comm%num_pe
      END IF
      nright = SIZE(right, 2)
      integral = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (first <= nright) THEN
         integral(:, first:nright:stride) = &
            MATMUL(CONJG(TRANSPOSE(left)), MATMUL(potential, right(:, first:nright:stride)))
      END IF
      IF (PRESENT(comm)) CALL comm%sum(integral)
   END SUBROUTINE upf_inverse_projector_pair

! **************************************************************************************************
!> \brief Integrate left^dagger * weights * right, without discarding intercenter terms.
!>        Use the same rule for beta/Delta, beta/Gaussian and all operator blocks.
!> \param left Local point rows and selected left columns.
!> \param right Matching local point rows and selected right columns.
!> \param weights Original quadrature measure for the local points.
!> \param integral New rectangular block, globally reduced if comm is supplied.
!> \param comm Optional communicator partitioning point rows; empty ranks participate.
! **************************************************************************************************
   SUBROUTINE upf_inverse_pair(left, right, weights, integral, comm)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      REAL(dp), INTENT(IN)                               :: weights(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      CALL check_pair(left, right, weights, SHAPE(integral))
      integral = CMPLX(0.0_dp, 0.0_dp, dp)
      CALL add_pair(left, right, weights, integral)
      IF (PRESENT(comm)) CALL comm%sum(integral)
   END SUBROUTINE upf_inverse_pair

! **************************************************************************************************
!> \brief Differentiate both field legs and the original quadrature measure.
!> \param left ...
!> \param right ...
!> \param weights ...
!> \param left_response Response of local left fields.
!> \param right_response Response of local right fields.
!> \param weights_response Response of the same local measure, including strain Jacobians.
!> \param response New rectangular response block.
!> \param comm ...
! **************************************************************************************************
   SUBROUTINE upf_inverse_pair_response(left, right, weights, left_response, right_response, &
                                        weights_response, response, comm)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      REAL(dp), INTENT(IN)                               :: weights(:)
      COMPLEX(dp), INTENT(IN)                            :: left_response(:, :), right_response(:, :)
      REAL(dp), INTENT(IN)                               :: weights_response(:)
      COMPLEX(dp), INTENT(OUT)                           :: response(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      CALL check_pair(left, right, weights, SHAPE(response))
      CPASSERT(ALL(SHAPE(left_response) == SHAPE(left)))
      CPASSERT(ALL(SHAPE(right_response) == SHAPE(right)))
      CPASSERT(SIZE(weights_response) == SIZE(weights))
      response = CMPLX(0.0_dp, 0.0_dp, dp)
      CALL add_pair(left_response, right, weights, response)
      CALL add_pair(left, right_response, weights, response)
      CALL add_pair(left, right, weights_response, response)
      IF (PRESENT(comm)) CALL comm%sum(response)
   END SUBROUTINE upf_inverse_pair_response

! **************************************************************************************************
!> \brief Semilocal rectangular block for density, Cartesian density gradient and tau potentials.
!>        Integral of vn L*R + vg.(grad(L*)R+L*grad(R)) + vt grad(L*).grad(R)/2.
!>        vgradient is dE/d(grad n), not dE/dsigma. Cartesian gradients are physical Bloch
!>        gradients; supplying gradients of periodic factors alone would omit k terms.
!>        Apply to GG/GD/DG/DD blocks and retain the original augmentation pullback separately.
!> \param left Local original Gaussian or difference-wave values.
!> \param right Matching right values.
!> \param left_gradient Cartesian spatial derivatives, axis last.
!> \param right_gradient ...
!> \param weights Original local quadrature measure.
!> \param vdensity Potential conjugate to smooth density.
!> \param vgradient Cartesian potential conjugate to its gradient, axis last.
!> \param vtau Potential conjugate to tau=sum(f*|grad psi|**2)/2.
!> \param integral New rectangular operator block.
!> \param comm Optional point-row communicator; reduction occurs once per block.
!> \param left_laplacian Optional Cartesian Laplacian of the left fields.
!> \param right_laplacian Optional Cartesian Laplacian of the right fields.
!> \param vlaplacian Optional potential conjugate to the density Laplacian.
! **************************************************************************************************
   SUBROUTINE upf_inverse_semilocal_pair(left, right, left_gradient, right_gradient, weights, &
                                         vdensity, vgradient, vtau, integral, comm, left_laplacian, right_laplacian, vlaplacian)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :), &
                                                            left_gradient(:, :, :), &
                                                            right_gradient(:, :, :)
      REAL(dp), INTENT(IN)                               :: weights(:), vdensity(:), &
                                                            vgradient(:, :), vtau(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: left_laplacian(:, :), &
                                                            right_laplacian(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: vlaplacian(:)

      COMPLEX(dp), ALLOCATABLE                           :: work(:, :)
      INTEGER                                            :: axis, nright
      LOGICAL                                            :: gradient_active(3), laplacian_active, &
                                                            tau_active

      CALL check_semilocal(left, right, left_gradient, right_gradient, weights, &
                           vdensity, vgradient, vtau, SHAPE(integral))
      laplacian_active = .FALSE.
      IF (PRESENT(vlaplacian)) THEN
         CPASSERT(PRESENT(left_laplacian))
         CPASSERT(PRESENT(right_laplacian))
         CPASSERT(ALL(SHAPE(left_laplacian) == SHAPE(left)))
         CPASSERT(ALL(SHAPE(right_laplacian) == SHAPE(right)))
         CPASSERT(SIZE(vlaplacian) == SIZE(weights))
         laplacian_active = ANY(vlaplacian /= 0.0_dp)
      END IF
      integral = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (.NOT. ANY(weights /= 0.0_dp) .OR. &
          .NOT. (ANY(vdensity /= 0.0_dp) .OR. ANY(vgradient /= 0.0_dp) .OR. ANY(vtau /= 0.0_dp) .OR. laplacian_active)) THEN
         IF (PRESENT(comm)) CALL comm%sum(integral)
         RETURN
      END IF
      DO axis = 1, 3
         gradient_active(axis) = ANY(vgradient(:, axis) /= 0.0_dp)
      END DO
      tau_active = ANY(vtau /= 0.0_dp)
      nright = SIZE(right, 2)
      ALLOCATE (work(SIZE(right, 1), nright))
      work(:, :) = SPREAD(vdensity, 2, nright)*right
      DO axis = 1, 3
         IF (.NOT. gradient_active(axis)) CYCLE
         work(:, :) = work + SPREAD(vgradient(:, axis), 2, nright)*right_gradient(:, :, axis)
      END DO
      IF (laplacian_active) work(:, :) = work + SPREAD(vlaplacian, 2, nright)*right_laplacian
      CALL add_pair(left, work, weights, integral)
      IF (laplacian_active) THEN
         work(:, :) = SPREAD(vlaplacian, 2, nright)*right
         CALL add_pair(left_laplacian, work, weights, integral)
      END IF
      DO axis = 1, 3
         IF (.NOT. gradient_active(axis) .AND. .NOT. tau_active .AND. .NOT. laplacian_active) CYCLE
         work(:, :) = SPREAD(vgradient(:, axis), 2, nright)*right
         IF (tau_active) work(:, :) = work + 0.5_dp*SPREAD(vtau, 2, nright)*right_gradient(:, :, axis)
         IF (laplacian_active) work(:, :) = work + 2.0_dp*SPREAD(vlaplacian, 2, nright)*right_gradient(:, :, axis)
         CALL add_pair(left_gradient(:, :, axis), work, weights, integral)
      END DO
      IF (PRESENT(comm)) CALL comm%sum(integral)
   END SUBROUTINE upf_inverse_semilocal_pair

! **************************************************************************************************
!> \brief Response of the same semilocal block, including moving gradients, potentials and measure.
!>        Geometry responses of spatial gradients must include the inverse and field Hessians.
!> \param left ...
!> \param right ...
!> \param left_gradient ...
!> \param right_gradient ...
!> \param weights ...
!> \param vdensity ...
!> \param vgradient ...
!> \param vtau ...
!> \param left_response ...
!> \param right_response ...
!> \param left_gradient_response ...
!> \param right_gradient_response ...
!> \param weights_response ...
!> \param vdensity_response Zero for a frozen conjugate potential.
!> \param vgradient_response ...
!> \param vtau_response ...
!> \param response New rectangular response block.
!> \param comm ...
!> \param left_laplacian Optional Cartesian Laplacian of the left fields.
!> \param right_laplacian Optional Cartesian Laplacian of the right fields.
!> \param vlaplacian Optional conjugate potential of the density Laplacian.
!> \param left_laplacian_response Joint response of left_laplacian.
!> \param right_laplacian_response Joint response of right_laplacian.
!> \param vlaplacian_response Optional explicit response of vlaplacian.
! **************************************************************************************************
   SUBROUTINE upf_inverse_semilocal_response(left, right, left_gradient, right_gradient, weights, &
                                             vdensity, vgradient, vtau, left_response, right_response, &
                                             left_gradient_response, right_gradient_response, &
                                             weights_response, vdensity_response, vgradient_response, &
                                             vtau_response, response, comm, left_laplacian, right_laplacian, vlaplacian, &
                                             left_laplacian_response, right_laplacian_response, vlaplacian_response)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :), &
                                                            left_gradient(:, :, :), &
                                                            right_gradient(:, :, :)
      REAL(dp), INTENT(IN)                               :: weights(:), vdensity(:), &
                                                            vgradient(:, :), vtau(:)
      COMPLEX(dp), INTENT(IN) :: left_response(:, :), right_response(:, :), &
         left_gradient_response(:, :, :), right_gradient_response(:, :, :)
      REAL(dp), INTENT(IN)                               :: weights_response(:), &
                                                            vdensity_response(:), &
                                                            vgradient_response(:, :), &
                                                            vtau_response(:)
      COMPLEX(dp), INTENT(OUT)                           :: response(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: left_laplacian(:, :), &
                                                            right_laplacian(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: vlaplacian(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: left_laplacian_response(:, :), &
                                                            right_laplacian_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: vlaplacian_response(:)

      COMPLEX(dp), ALLOCATABLE                           :: work(:, :)

      CALL check_semilocal(left, right, left_gradient, right_gradient, weights, &
                           vdensity, vgradient, vtau, SHAPE(response))
      CALL check_semilocal(left_response, right_response, left_gradient_response, right_gradient_response, &
                           weights_response, vdensity_response, vgradient_response, vtau_response, SHAPE(response))
      CPASSERT(ALL(SHAPE(left_response) == SHAPE(left)))
      CPASSERT(ALL(SHAPE(right_response) == SHAPE(right)))
      ALLOCATE (work(SIZE(response, 1), SIZE(response, 2)))
      ! Linearity in either field leg and in each potential/measure gives the complete response.
      CALL upf_inverse_semilocal_pair(left_response, right, left_gradient_response, right_gradient, &
                                      weights, vdensity, vgradient, vtau, response, left_laplacian=left_laplacian_response, &
                                      right_laplacian=right_laplacian, vlaplacian=vlaplacian)
      CALL upf_inverse_semilocal_pair(left, right_response, left_gradient, right_gradient_response, &
                                      weights, vdensity, vgradient, vtau, work, left_laplacian=left_laplacian, &
                                      right_laplacian=right_laplacian_response, vlaplacian=vlaplacian)
      response = response + work
      CALL upf_inverse_semilocal_pair(left, right, left_gradient, right_gradient, &
                                      weights_response, vdensity, vgradient, vtau, work, left_laplacian=left_laplacian, &
                                      right_laplacian=right_laplacian, vlaplacian=vlaplacian)
      response = response + work
      CALL upf_inverse_semilocal_pair(left, right, left_gradient, right_gradient, &
                                      weights, vdensity_response, vgradient_response, vtau_response, work, &
                                      left_laplacian=left_laplacian, right_laplacian=right_laplacian, &
                                      vlaplacian=vlaplacian_response)
      response = response + work
      IF (PRESENT(comm)) CALL comm%sum(response)
   END SUBROUTINE upf_inverse_semilocal_response

! **************************************************************************************************
!> \brief Smooth density descriptors whose adjoint is the semilocal pair operator.
!>        Per-spin AO density includes occupations and k weights. Values/gradients are U*chi.
!>        Caller must add original charge, gradient and independent kinetic augmentation.
!>        A charge kernel does not determine a missing kinetic augmentation kernel.
!> \param soft Local inverse basis values.
!> \param soft_gradient Physical Cartesian Bloch gradients, axis last.
!> \param ao_density Hermitian density matrix in reconstructed Gaussian variables.
!> \param density Smooth local point density.
!> \param gradient Optional smooth Cartesian density gradient, axis last.
!> \param tau Smooth kinetic-energy density, with factor one half.
!> \param coefficients Optional original orbital factors certified for ao_density by the caller.
!> \param occupations Matching nonnegative orbital occupations, without k weights.
!> \param coefficients_direction Optional original coefficient response for a signed ao_density direction.
!> \param occupations_direction Matching signed occupation response.
!> \param orbital_laplacian Optional Cartesian Laplacian of the smooth orbital basis.
!> \param density_laplacian Optional Cartesian density Laplacian, paired with orbital_laplacian.
! **************************************************************************************************
   SUBROUTINE upf_inverse_smooth_density(soft, soft_gradient, ao_density, density, gradient, tau, coefficients, occupations, &
                                         coefficients_direction, occupations_direction, orbital_laplacian, density_laplacian)
      COMPLEX(dp), INTENT(IN)                            :: soft(:, :), soft_gradient(:, :, :), &
                                                            ao_density(:, :)
      REAL(dp), INTENT(OUT)                              :: density(:)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: gradient(:, :)
      REAL(dp), INTENT(OUT)                              :: tau(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: occupations(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_direction(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: occupations_direction(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: orbital_laplacian(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: density_laplacian(:)

      COMPLEX(dp), ALLOCATABLE :: derivative(:, :), derivative_direction(:, :), weighted(:, :), &
         weighted_direction(:, :), work(:, :), work_direction(:, :)
      INTEGER                                            :: axis, i, n, noccupied, npoint
      INTEGER, ALLOCATABLE                               :: occupied(:)
      LOGICAL                                            :: valid
      LOGICAL, ALLOCATABLE                               :: selected(:)

      n = SIZE(soft, 2)
      npoint = SIZE(soft, 1)
      CPASSERT(ALL(SHAPE(ao_density) == [n, n]))
      CPASSERT(ALL(SHAPE(soft_gradient) == [npoint, n, 3]))
      CPASSERT(SIZE(density) == npoint .AND. SIZE(tau) == npoint)
      IF (PRESENT(gradient)) THEN
         CPASSERT(ALL(SHAPE(gradient) == [npoint, 3]))
      END IF
      valid = PRESENT(orbital_laplacian) .EQV. PRESENT(density_laplacian)
      CPASSERT(valid)
      IF (PRESENT(density_laplacian)) THEN
         CPASSERT(ALL(SHAPE(orbital_laplacian) == SHAPE(soft)))
         CPASSERT(SIZE(density_laplacian) == npoint)
         density_laplacian = 0.0_dp
      END IF
      CALL check_density(ao_density)
      CPASSERT(PRESENT(coefficients) .EQV. PRESENT(occupations))
      valid = PRESENT(coefficients_direction) .EQV. PRESENT(occupations_direction)
      CPASSERT(valid)
      valid = .NOT. PRESENT(coefficients_direction) .OR. PRESENT(coefficients)
      CPASSERT(valid)
      IF (PRESENT(coefficients)) THEN
         valid = SIZE(coefficients, 1) == n .AND. SIZE(coefficients, 2) == SIZE(occupations)
         CPASSERT(valid)
         valid = ALL(ieee_is_finite(REAL(coefficients, dp))) .AND. ALL(ieee_is_finite(AIMAG(coefficients)))
         CPASSERT(valid)
         valid = ALL(ieee_is_finite(occupations)) .AND. ALL(occupations >= 0.0_dp)
         CPASSERT(valid)
         ALLOCATE (selected(SIZE(occupations)))
         selected(:) = occupations > 0.0_dp
         IF (PRESENT(coefficients_direction)) THEN
            valid = ALL(SHAPE(coefficients_direction) == SHAPE(coefficients))
            CPASSERT(valid)
            valid = ALL(ieee_is_finite(REAL(coefficients_direction, dp)))
            CPASSERT(valid)
            valid = ALL(ieee_is_finite(AIMAG(coefficients_direction)))
            CPASSERT(valid)
            CPASSERT(SIZE(occupations_direction) == SIZE(occupations))
            CPASSERT(ALL(ieee_is_finite(occupations_direction)))
            selected(:) = selected .OR. occupations_direction /= 0.0_dp
         END IF
         noccupied = COUNT(selected)
         density = 0.0_dp
         IF (PRESENT(gradient)) gradient = 0.0_dp
         tau = 0.0_dp
         IF (noccupied == 0) RETURN
         ALLOCATE (occupied(noccupied), work(npoint, noccupied), derivative(npoint, noccupied), &
                   weighted(npoint, noccupied))
         occupied(:) = PACK([(i, i=1, SIZE(occupations))], selected)
         ! Form all three descriptors from the same orbitals. Contracting a rounded C f C^dagger
         ! independently can lose their one-orbital identities near a node.
         work(:, :) = MATMUL(soft, coefficients(:, occupied))
         DO i = 1, noccupied
            weighted(:, i) = occupations(occupied(i))*work(:, i)
         END DO
         IF (PRESENT(coefficients_direction)) THEN
            ALLOCATE (work_direction(npoint, noccupied), weighted_direction(npoint, noccupied), &
                      derivative_direction(npoint, noccupied))
            work_direction(:, :) = MATMUL(soft, coefficients_direction(:, occupied))
            DO i = 1, noccupied
               weighted_direction(:, i) = occupations(occupied(i))*work_direction(:, i) + &
                                          occupations_direction(occupied(i))*work(:, i)
            END DO
            density = REAL(SUM(CONJG(work_direction)*weighted + CONJG(work)*weighted_direction, DIM=2), dp)
            DO axis = 1, 3
               derivative(:, :) = MATMUL(soft_gradient(:, :, axis), coefficients(:, occupied))
               derivative_direction(:, :) = MATMUL(soft_gradient(:, :, axis), coefficients_direction(:, occupied))
               IF (PRESENT(gradient)) THEN
                  gradient(:, axis) = 2.0_dp*REAL(SUM(CONJG(derivative_direction)*weighted + &
                                                      CONJG(derivative)*weighted_direction, DIM=2), dp)
               END IF
               DO i = 1, noccupied
                  tau = tau + occupations(occupied(i))*REAL(CONJG(derivative(:, i))*derivative_direction(:, i), dp) + &
                        0.5_dp*occupations_direction(occupied(i))*REAL(CONJG(derivative(:, i))*derivative(:, i), dp)
               END DO
            END DO
            IF (PRESENT(density_laplacian)) THEN
               derivative(:, :) = MATMUL(orbital_laplacian, coefficients(:, occupied))
               derivative_direction(:, :) = MATMUL(orbital_laplacian, coefficients_direction(:, occupied))
               density_laplacian = 4.0_dp*tau + 2.0_dp*REAL(SUM(CONJG(derivative_direction)*weighted + &
                                                                CONJG(derivative)*weighted_direction, DIM=2), dp)
            END IF
            RETURN
         END IF
         density = REAL(SUM(CONJG(work)*weighted, DIM=2), dp)
         DO axis = 1, 3
            derivative(:, :) = MATMUL(soft_gradient(:, :, axis), coefficients(:, occupied))
            IF (PRESENT(gradient)) gradient(:, axis) = 2.0_dp*REAL(SUM(CONJG(derivative)*weighted, DIM=2), dp)
            DO i = 1, noccupied
               tau = tau + 0.5_dp*occupations(occupied(i))*REAL(CONJG(derivative(:, i))*derivative(:, i), dp)
            END DO
         END DO
         IF (PRESENT(density_laplacian)) THEN
            derivative(:, :) = MATMUL(orbital_laplacian, coefficients(:, occupied))
            density_laplacian = 4.0_dp*tau + 2.0_dp*REAL(SUM(CONJG(derivative)*weighted, DIM=2), dp)
         END IF
         RETURN
      END IF
      ALLOCATE (work(npoint, n), derivative(npoint, n))
      work(:, :) = MATMUL(soft, ao_density)
      density = REAL(SUM(CONJG(soft)*work, DIM=2), dp)
      tau = 0.0_dp
      DO axis = 1, 3
         IF (PRESENT(gradient)) gradient(:, axis) = 2.0_dp*REAL(SUM(CONJG(soft_gradient(:, :, axis))*work, DIM=2), dp)
         derivative(:, :) = MATMUL(soft_gradient(:, :, axis), ao_density)
         tau = tau + 0.5_dp*REAL(SUM(CONJG(soft_gradient(:, :, axis))*derivative, DIM=2), dp)
      END DO
      IF (PRESENT(density_laplacian)) THEN
         density_laplacian = 4.0_dp*tau + 2.0_dp*REAL(SUM(CONJG(orbital_laplacian)*work, DIM=2), dp)
      END IF
   END SUBROUTINE upf_inverse_smooth_density

! **************************************************************************************************
!> \brief Inverse density descriptors minus an explicitly supplied Gaussian reference.
!>        Difference/sum products retain the intercenter cross terms without subtracting
!>        two large densities. Original charge and kinetic augmentation are added separately.
!> \param reference Gaussian reference values, in the same AO order as soft.
!> \param reference_gradient Physical Cartesian gradients of the reference.
!> \param soft Inverse Gaussian values U*chi.
!> \param soft_gradient ...
!> \param ao_density Hermitian occupation matrix in the reconstructed variables.
!> \param density Signed point density difference.
!> \param gradient Signed Cartesian density-gradient difference.
!> \param tau Signed kinetic-density difference, with factor one half.
! **************************************************************************************************
   SUBROUTINE upf_inverse_density_residual(reference, reference_gradient, soft, soft_gradient, &
                                           ao_density, density, gradient, tau)
      COMPLEX(dp), INTENT(IN)                            :: reference(:, :), &
                                                            reference_gradient(:, :, :), &
                                                            soft(:, :), soft_gradient(:, :, :), &
                                                            ao_density(:, :)
      REAL(dp), INTENT(OUT)                              :: density(:), gradient(:, :), tau(:)

      CALL upf_inverse_cross_density(soft - reference, soft + reference, &
                                     soft_gradient - reference_gradient, soft_gradient + reference_gradient, &
                                     ao_density, density, gradient, tau)
   END SUBROUTINE upf_inverse_density_residual

! **************************************************************************************************
!> \brief Real cross-density descriptors with a Hermitian AO density.
!>        A center difference paired with the full field sum retains every intercenter product.
!>        The adjoint for real potentials is the Hermitian part of the semilocal pair operator.
!> \param left Local difference-wave or Gaussian row block.
!> \param right Matching full environmental row block, in the same AO order.
!> \param left_gradient Optional Cartesian Bloch gradients, required for gradient or tau output.
!> \param right_gradient Matching optional gradients, axis last.
!> \param ao_density Hermitian occupation density in the reconstructed variables.
!> \param density Real signed cross density.
!> \param gradient Optional Cartesian density gradient.
!> \param tau Optional real kinetic cross density with factor one half.
! **************************************************************************************************
   SUBROUTINE upf_inverse_cross_density(left, right, left_gradient, right_gradient, &
                                        ao_density, density, gradient, tau)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: left_gradient(:, :, :), &
                                                            right_gradient(:, :, :)
      COMPLEX(dp), INTENT(IN)                            :: ao_density(:, :)
      REAL(dp), INTENT(OUT)                              :: density(:)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: gradient(:, :), tau(:)

      COMPLEX(dp), ALLOCATABLE                           :: derivative(:, :), work(:, :)
      INTEGER                                            :: axis, n, npoint

      n = SIZE(right, 2)
      npoint = SIZE(right, 1)
      CPASSERT(ALL(SHAPE(left) == SHAPE(right)))
      CPASSERT(ALL(SHAPE(ao_density) == [n, n]))
      CPASSERT(SIZE(density) == npoint)
      IF (PRESENT(gradient) .OR. PRESENT(tau)) THEN
         CPASSERT(PRESENT(left_gradient) .AND. PRESENT(right_gradient))
         CPASSERT(ALL(SHAPE(right_gradient) == [npoint, n, 3]))
         CPASSERT(ALL(SHAPE(left_gradient) == SHAPE(right_gradient)))
      END IF
      IF (PRESENT(gradient)) THEN
         CPASSERT(ALL(SHAPE(gradient) == [npoint, 3]))
      END IF
      IF (PRESENT(tau)) THEN
         CPASSERT(SIZE(tau) == npoint)
      END IF
      CALL check_density(ao_density)
      ALLOCATE (work(npoint, n))
      work(:, :) = MATMUL(right, ao_density)
      density = REAL(SUM(CONJG(left)*work, DIM=2), dp)
      IF (.NOT. PRESENT(gradient) .AND. .NOT. PRESENT(tau)) RETURN
      ALLOCATE (derivative(npoint, n))
      IF (PRESENT(tau)) tau = 0.0_dp
      DO axis = 1, 3
         derivative(:, :) = MATMUL(right_gradient(:, :, axis), ao_density)
         IF (PRESENT(gradient)) THEN
            gradient(:, axis) = REAL(SUM(CONJG(left_gradient(:, :, axis))*work + &
                                         CONJG(left)*derivative, DIM=2), dp)
         END IF
         IF (PRESENT(tau)) tau = tau + 0.5_dp*REAL(SUM(CONJG(left_gradient(:, :, axis))*derivative, DIM=2), dp)
      END DO
   END SUBROUTINE upf_inverse_cross_density

! **************************************************************************************************
!> \brief Semilocal adjoint of the signed inverse-minus-Gaussian density descriptors.
!>        Original augmentation remains separate. This Hermitian operator retains both legs
!>        of every cross term, including those between distinct Gaussian and UPF centers.
!> \param reference ...
!> \param reference_gradient ...
!> \param soft ...
!> \param soft_gradient ...
!> \param weights Original point measure.
!> \param vdensity ...
!> \param vgradient ...
!> \param vtau ...
!> \param integral New square AO residual operator.
!> \param comm Optional point-row communicator, including empty ranks.
! **************************************************************************************************
   SUBROUTINE upf_inverse_semilocal_residual(reference, reference_gradient, soft, soft_gradient, &
                                             weights, vdensity, vgradient, vtau, integral, comm)
      COMPLEX(dp), INTENT(IN)                            :: reference(:, :), &
                                                            reference_gradient(:, :, :), &
                                                            soft(:, :), soft_gradient(:, :, :)
      REAL(dp), INTENT(IN)                               :: weights(:), vdensity(:), &
                                                            vgradient(:, :), vtau(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      CPASSERT(ALL(SHAPE(reference) == SHAPE(soft)))
      CPASSERT(ALL(SHAPE(reference_gradient) == SHAPE(soft_gradient)))
      CALL upf_inverse_semilocal_pair(soft - reference, soft + reference, &
                                      soft_gradient - reference_gradient, soft_gradient + reference_gradient, &
                                      weights, vdensity, vgradient, vtau, integral, comm)
      integral = 0.5_dp*(integral + CONJG(TRANSPOSE(integral)))
   END SUBROUTINE upf_inverse_semilocal_residual

! **************************************************************************************************
!> \brief Validate Hermitian density input independently of the subsequent field contraction.
!> \param density ...
! **************************************************************************************************
   SUBROUTINE check_density(density)
      COMPLEX(dp), INTENT(IN)                            :: density(:, :)

      REAL(dp)                                           :: tolerance

      CPASSERT(SIZE(density, 1) == SIZE(density, 2))
      IF (SIZE(density, 1) == 0) RETURN
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(density)))
      IF (.NOT. (MAXVAL(ABS(density - CONJG(TRANSPOSE(density)))) <= tolerance)) THEN
         CPABORT("Inverse AO density must be Hermitian")
      END IF
   END SUBROUTINE check_density

! **************************************************************************************************
!> \brief Accumulate a local rectangular contraction, allowing zero local points/columns.
!> \param left ...
!> \param right ...
!> \param weights ...
!> \param integral ...
! **************************************************************************************************
   SUBROUTINE add_pair(left, right, weights, integral)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      REAL(dp), INTENT(IN)                               :: weights(:)
      COMPLEX(dp), INTENT(INOUT)                         :: integral(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: work(:, :)
      INTEGER                                            :: nleft, npoint, nright

      npoint = SIZE(weights)
      nleft = SIZE(left, 2)
      nright = SIZE(right, 2)
      IF (npoint == 0 .OR. nleft == 0 .OR. nright == 0) RETURN
      IF (.NOT. ANY(weights /= 0.0_dp)) RETURN
      ALLOCATE (work(npoint, nright))
      work(:, :) = SPREAD(weights, 2, nright)*right
      CALL zgemm('C', 'N', nleft, nright, npoint, CMPLX(1.0_dp, 0.0_dp, dp), left, npoint, &
                 work, npoint, CMPLX(1.0_dp, 0.0_dp, dp), integral, nleft)
   END SUBROUTINE add_pair

! **************************************************************************************************
!> \brief Validate local point dimensions and finite original measure.
!> \param left ...
!> \param right ...
!> \param weights ...
!> \param output_shape ...
! **************************************************************************************************
   SUBROUTINE check_pair(left, right, weights, output_shape)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      REAL(dp), INTENT(IN)                               :: weights(:)
      INTEGER, INTENT(IN)                                :: output_shape(2)

      IF (.NOT. (SIZE(left, 1) == SIZE(weights) .AND. SIZE(right, 1) == SIZE(weights))) THEN
         CPABORT("Inconsistent inverse quadrature dimensions")
      END IF
      CPASSERT(ALL(output_shape == [SIZE(left, 2), SIZE(right, 2)]))
      CPASSERT(ALL(ieee_is_finite(weights)))
   END SUBROUTINE check_pair

! **************************************************************************************************
!> \brief ...
!> \param left ...
!> \param right ...
!> \param left_gradient ...
!> \param right_gradient ...
!> \param weights ...
!> \param vdensity ...
!> \param vgradient ...
!> \param vtau ...
!> \param output_shape ...
! **************************************************************************************************
   SUBROUTINE check_semilocal(left, right, left_gradient, right_gradient, weights, vdensity, vgradient, vtau, output_shape)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :), &
                                                            left_gradient(:, :, :), &
                                                            right_gradient(:, :, :)
      REAL(dp), INTENT(IN)                               :: weights(:), vdensity(:), &
                                                            vgradient(:, :), vtau(:)
      INTEGER, INTENT(IN)                                :: output_shape(2)

      CALL check_pair(left, right, weights, output_shape)
      IF (.NOT. (ALL(SHAPE(left_gradient) == [SIZE(left, 1), SIZE(left, 2), 3]))) THEN
         CPABORT("Inconsistent inverse quadrature dimensions")
      END IF
      IF (.NOT. (ALL(SHAPE(right_gradient) == [SIZE(right, 1), SIZE(right, 2), 3]))) THEN
         CPABORT("Inconsistent inverse quadrature dimensions")
      END IF
      IF (.NOT. (SIZE(vdensity) == SIZE(weights) .AND. SIZE(vtau) == SIZE(weights))) THEN
         CPABORT("Inconsistent inverse quadrature dimensions")
      END IF
      CPASSERT(ALL(SHAPE(vgradient) == [SIZE(weights), 3]))
   END SUBROUTINE check_semilocal

END MODULE upf_inverse_quadrature

!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Original inverse defining matrices resolved by physical lattice translation.
!>        C_Q=sum_T <beta_T|Delta_(T+Q)> and B_Q=sum_T <beta_T|chi_(T+Q)> on the
!>        actual distributed point quadrature. Their Fourier sums recover the original
!>        finite-image Bloch defining matrices without assigning Bloch W to individual images.
! **************************************************************************************************
MODULE qs_upf_inverse_lattice
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_periodic,&
                                              gaussian_basis_workspace_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_atom_angular_average,&
                                              qs_upf_inverse_atom_grid_ref_type
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_lattice_type,&
                                              qs_upf_inverse_type
   USE upf_inverse_lattice,             ONLY: upf_inverse_lattice_adjoint,&
                                              upf_inverse_lattice_error_bounds,&
                                              upf_inverse_lattice_init,&
                                              upf_inverse_lattice_project
   USE upf_inverse_quadrature,          ONLY: upf_inverse_pair,&
                                              upf_inverse_pair_response
   USE upf_projector_integrals,         ONLY: upf_projector_gaussian_overlap
   USE upf_radial_fields,               ONLY: upf_radial_fields_evaluate,&
                                              upf_radial_fields_periodic
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_centered_pairs, qs_upf_inverse_lattice_kernel
   PUBLIC :: qs_upf_inverse_cross_kinetic
   PUBLIC :: qs_upf_inverse_lattice_kernel_adjoint
   PUBLIC :: qs_upf_inverse_lattice_fields, qs_upf_inverse_lattice_field_adjoint
   PUBLIC :: qs_upf_inverse_lattice_geometry_adjoint, qs_upf_inverse_lattice_gaussian_adjoint
   PUBLIC :: qs_upf_inverse_lattice_prepare, qs_upf_inverse_lattice_adjoint
   PUBLIC :: qs_upf_inverse_lattice_delta_fields, qs_upf_inverse_lattice_intersects

CONTAINS

! **************************************************************************************************
!> \brief Own the original defining integrals and a controlled physical inverse coefficient sequence.
!>        The original point communicator computes C and B once. Complete B support remains
!>        separate from the solution domain. Increasing physical shells are accepted only when
!>        both the sequence and uniform Bloch error bounds satisfy the requested tolerance.
!>        These bounds concern the original finite defining quadrature and its supplied images.
!> \param frame Original common point distribution, unphased fields and native geometry.
!> \param state New owned convolution, original B and retained W sequence.
!> \param tolerance Absolute Frobenius bounds for the W sequence and every Bloch sum.
!> \param info Zero on success, one for LU failure, two for solve failure, three for an
!>        inconclusive uniform inverse bound, four for insufficient physical image support.
!> \param coefficient_images Optional fixed physical solution domain instead of adaptive shells.
!> \param max_shells Maximum adaptive shell extent in periodic directions, twelve by default.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_prepare(frame, state, tolerance, info, coefficient_images, max_shells)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_lattice_type), INTENT(OUT)     :: state
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: info
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :), max_shells

      COMPLEX(dp), ALLOCATABLE                           :: coupling(:, :, :), rhs(:, :, :)
      INTEGER                                            :: extent(3), i, image, ix, iy, iz, limit, &
                                                            nao, np, q, shell, status
      INTEGER, ALLOCATABLE                               :: images(:, :)

      CPASSERT(.NOT. frame%atom_local .AND. .NOT. frame%direct)
      CPASSERT(ieee_is_finite(tolerance) .AND. tolerance > 0.0_dp)
      state%tolerance = tolerance
      state%solve_tolerance = MIN(0.01_dp*tolerance, 1.0e-12_dp)
      CALL qs_upf_inverse_lattice_kernel(frame, state%overlap_images, coupling, state%overlaps)
      np = SIZE(coupling, 1)
      nao = SIZE(state%overlaps, 2)
      limit = 12
      IF (PRESENT(max_shells)) limit = max_shells
      CPASSERT(limit >= 0)
      IF (PRESENT(coefficient_images)) THEN
         CALL check_lattice_images(frame, coefficient_images)
         CPASSERT(SIZE(coefficient_images, 2) > 0)
         limit = 0
      END IF
      DO shell = 0, limit
         IF (PRESENT(coefficient_images)) THEN
            ALLOCATE (images, SOURCE=coefficient_images)
         ELSE
            extent = shell*MIN(frame%periodicity, MAXVAL(ABS(state%overlap_images), DIM=2))
            ALLOCATE (images(3, PRODUCT(2*extent + 1)))
            image = 0
            DO iz = -extent(3), extent(3)
            DO iy = -extent(2), extent(2)
            DO ix = -extent(1), extent(1)
               image = image + 1
               images(:, image) = [ix, iy, iz]
            END DO
            END DO
            END DO
         END IF
         CALL upf_inverse_lattice_init(state%overlap_images, coupling, images, state%inverse, status)
         info = 1
         IF (status /= 0) RETURN
         ALLOCATE (rhs(np, nao, SIZE(images, 2)), state%coefficients(np, nao, SIZE(images, 2)))
         rhs = CMPLX(0.0_dp, 0.0_dp, dp)
         DO i = 1, SIZE(images, 2)
            DO q = 1, SIZE(state%overlap_images, 2)
               IF (ANY(images(:, i) /= state%overlap_images(:, q))) CYCLE
               rhs(:, :, i) = state%overlaps(:, :, q)
               EXIT
            END DO
         END DO
         CALL upf_inverse_lattice_project(state%inverse, rhs, state%coefficients, state%solve_tolerance, status)
         info = 2
         IF (status /= 0) RETURN
         CALL upf_inverse_lattice_error_bounds(state%inverse, state%coefficients, state%overlap_images, &
                                               state%overlaps, state%coefficient_error, state%bloch_error, &
                                               state%lower_bound, status)
         info = 3
         IF (status /= 0) RETURN
         IF (MAX(state%coefficient_error, state%bloch_error) <= tolerance) THEN
            state%ready = .TRUE.
            info = 0
            RETURN
         END IF
         info = 4
         IF (shell == limit) RETURN
         DEALLOCATE (images, rhs, state%coefficients)
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_prepare

! **************************************************************************************************
!> \brief Return the original defining-quadrature geometry transpose of the owned W sequence.
!>        The caller supplies the complete coefficient energy covector after its RI owner sum.
!>        Outputs belong to the original point owners and are not reduced here. Complete C_Q
!>        variations and the retained B_R rows are mapped back to the original defining support.
!> \param frame Unchanged original point distribution and native radial/Gaussian fields.
!> \param state Controlled physical convolution used for the forward RI integrals.
!> \param covector Complete W derivative, indexed (projector,AO,physical image).
!> \param point_geometry New owner-local Cartesian point derivative.
!> \param atom_geometry New owner-local Cartesian derivative in native atom order.
!> \param cell_geometry New owner-local cell-vector derivative at fixed Cartesian points/atoms.
!> \param weights_covector New owner-local original measure derivative, including zero weights.
!> \param info Zero on success, otherwise the coupled transpose solve status.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_adjoint(frame, state, covector, point_geometry, atom_geometry, &
                                             cell_geometry, weights_covector, info)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_upf_inverse_lattice_type), INTENT(IN)      :: state
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: point_geometry(:, :), &
                                                            atom_geometry(:, :), &
                                                            cell_geometry(3, 3), &
                                                            weights_covector(:)
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: coupling_covector(:, :, :), &
                                                            overlaps_covector(:, :, :), &
                                                            retained_covector(:, :, :)
      INTEGER                                            :: i, q

      CPASSERT(state%ready)
      CPASSERT(.NOT. frame%atom_local .AND. .NOT. frame%direct)
      CPASSERT(ALL(SHAPE(covector) == SHAPE(state%coefficients)))
      point_geometry = 0.0_dp
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      weights_covector = 0.0_dp
      ALLOCATE (retained_covector, MOLD=state%coefficients)
      ALLOCATE (coupling_covector, MOLD=state%inverse%coupling)
      ALLOCATE (overlaps_covector, MOLD=state%overlaps)
      CALL upf_inverse_lattice_adjoint(state%inverse, state%coefficients, covector, retained_covector, &
                                       coupling_covector, state%solve_tolerance, info)
      IF (info /= 0) RETURN
      overlaps_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      DO q = 1, SIZE(state%overlap_images, 2)
         DO i = 1, SIZE(state%inverse%images, 2)
            IF (ANY(state%overlap_images(:, q) /= state%inverse%images(:, i))) CYCLE
            overlaps_covector(:, :, q) = retained_covector(:, :, i)
            EXIT
         END DO
      END DO
      CALL qs_upf_inverse_lattice_kernel_adjoint(frame, state%inverse%kernel_images, coupling_covector, &
                                                 overlaps_covector, point_geometry, atom_geometry, &
                                                 cell_geometry, weights_covector)
   END SUBROUTINE qs_upf_inverse_lattice_adjoint

! **************************************************************************************************
!> \brief Evaluate a localized inverse AO image from its coupled physical-image coefficients.
!>        For AO image R, phi_R=chi_R-sum_Q Delta_(R-Q)*W_Q. W_Q retains the full
!>        projector matrix and the requested AO columns. No Bloch phase, minimum image,
!>        one-center projection, or further image truncation is applied. Scratch fields
!>        contain one physical image at a time. The caller owns the coefficient tail error.
!> \param frame Original basis, radial difference fields and physical geometry.
!> \param points Cartesian evaluation points, indexed (axis,point).
!> \param ao_image Physical integer AO translation R.
!> \param coefficient_images Distinct physical translations Q in coefficient order.
!> \param coefficients W_Q, indexed (projector,AO in ao_range,image).
!> \param ao_range Inclusive native AO column range.
!> \param value New localized soft values, indexed (point,AO in ao_range).
!> \param gradient Optional Cartesian gradients, axis last.
!> \param response Optional complete geometry response of the localized values.
!> \param gradient_response Optional response of the Cartesian gradients.
!> \param coefficients_response Coupled dW_Q, required for a geometry response.
!> \param point_response Physical point displacements, required for a geometry response.
!> \param atom_response Physical displacements of all original centers.
!> \param cell_response Cell-vector displacement at fixed integer images.
!> \param gaussian_factor Optional Gaussian multiplier, one for soft and two for soft-plus-Gaussian fields.
!> \param workspace Optional Gaussian scratch storage per atom. Every requested field is recomputed.
!> \param bare_gradient Optional unscaled Cartesian gradient of the original Gaussian image.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_fields(frame, points, ao_image, coefficient_images, coefficients, ao_range, &
                                            value, gradient, response, gradient_response, coefficients_response, &
                                            point_response, atom_response, cell_response, gaussian_factor, workspace, &
                                            bare_gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: ao_image(3), coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :, :)
      INTEGER, INTENT(IN)                                :: ao_range(2)
      COMPLEX(dp), INTENT(OUT)                           :: value(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: gradient(:, :, :), response(:, :), &
                                                            gradient_response(:, :, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3), gaussian_factor
      TYPE(gaussian_basis_workspace_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: workspace(:)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: bare_gradient(:, :, :)

      COMPLEX(dp), ALLOCATABLE :: delta(:, :), delta_gradient(:, :, :), &
         delta_gradient_response(:, :, :), delta_response(:, :), gaussian(:, :), &
         gaussian_gradient(:, :, :), gaussian_gradient_response(:, :, :), gaussian_response(:, :)
      INTEGER                                            :: atom, axis, first, last, n, nao, np, q, &
                                                            single_image(3, 1), source_first, &
                                                            source_last
      LOGICAL                                            :: derivative, gradients
      REAL(dp)                                           :: factor, point_bounds(3, 2)
      TYPE(gaussian_basis_workspace_type), POINTER       :: scratch
      TYPE(gaussian_basis_workspace_type), TARGET        :: local_workspace

      CALL check_lattice_images(frame, coefficient_images)
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      CPASSERT(SIZE(points, 1) == 3)
      np = SIZE(frame%coefficients, 1)
      n = SIZE(points, 2)
      nao = ao_range(2) - ao_range(1) + 1
      CPASSERT(nao > 0 .AND. ao_range(1) > 0)
      CPASSERT(ao_range(2) <= SIZE(frame%gaussian, 2))
      CPASSERT(SIZE(coefficients, 1) == np)
      CPASSERT(SIZE(coefficients, 2) == nao)
      CPASSERT(SIZE(coefficients, 3) == SIZE(coefficient_images, 2))
      CPASSERT(ALL(SHAPE(value) == [n, nao]))
      derivative = PRESENT(response)
      gradients = PRESENT(gradient)
      CPASSERT(.NOT. PRESENT(gradient_response) .OR. (derivative .AND. gradients))
      IF (gradients) THEN
         CPASSERT(ALL(SHAPE(gradient) == [n, nao, 3]))
      END IF
      IF (PRESENT(bare_gradient)) THEN
         CPASSERT(ALL(SHAPE(bare_gradient) == [n, nao, 3]))
         bare_gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (derivative) THEN
         CPASSERT(PRESENT(coefficients_response))
         CPASSERT(PRESENT(point_response))
         CPASSERT(PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response))
         CPASSERT(ALL(SHAPE(response) == SHAPE(value)))
         CPASSERT(ALL(SHAPE(coefficients_response) == SHAPE(coefficients)))
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (PRESENT(gradient_response)) THEN
         CPASSERT(ALL(SHAPE(gradient_response) == [n, nao, 3]))
         gradient_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      factor = 1.0_dp
      IF (PRESENT(gaussian_factor)) factor = gaussian_factor
      IF (PRESENT(workspace)) THEN
         CPASSERT(SIZE(workspace) == SIZE(frame%bases))
      END IF
      value = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (gradients) gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      single_image(:, 1) = ao_image
      DO atom = 1, SIZE(frame%bases)
         first = MAX(frame%ao_first(atom), ao_range(1))
         last = MIN(frame%ao_last(atom), ao_range(2))
         IF (last < first) CYCLE
         scratch => local_workspace
         IF (PRESENT(workspace)) scratch => workspace(atom)
         ALLOCATE (gaussian(n, frame%bases(atom)%gto_basis_set%nsgf))
         IF (gradients .OR. PRESENT(bare_gradient)) ALLOCATE (gaussian_gradient(n, SIZE(gaussian, 2), 3))
         IF (derivative) ALLOCATE (gaussian_response(n, SIZE(gaussian, 2)))
         IF (PRESENT(gradient_response)) ALLOCATE (gaussian_gradient_response(n, SIZE(gaussian, 2), 3))
         IF (derivative) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], gaussian, &
                                                gaussian_gradient, gaussian_response, gaussian_gradient_response, &
                                                point_response, atom_response(:, atom), cell_response, workspace=scratch)
         ELSE
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], gaussian, gaussian_gradient, &
                                                workspace=scratch)
         END IF
         source_first = first - frame%ao_first(atom) + 1
         source_last = last - frame%ao_first(atom) + 1
         first = first - ao_range(1) + 1
         last = last - ao_range(1) + 1
         value(:, first:last) = factor*gaussian(:, source_first:source_last)
         IF (gradients) gradient(:, first:last, :) = factor*gaussian_gradient(:, source_first:source_last, :)
         IF (PRESENT(bare_gradient)) bare_gradient(:, first:last, :) = gaussian_gradient(:, source_first:source_last, :)
         IF (derivative) response(:, first:last) = factor*gaussian_response(:, source_first:source_last)
         IF (PRESENT(gradient_response)) THEN
            gradient_response(:, first:last, :) = factor*gaussian_gradient_response(:, source_first:source_last, :)
            DEALLOCATE (gaussian_gradient_response)
         END IF
         IF (derivative) DEALLOCATE (gaussian_response)
         IF (ALLOCATED(gaussian_gradient)) DEALLOCATE (gaussian_gradient)
         DEALLOCATE (gaussian)
      END DO
      ALLOCATE (delta(n, np))
      IF (gradients) ALLOCATE (delta_gradient(n, np, 3))
      IF (derivative) ALLOCATE (delta_response(n, np))
      IF (PRESENT(gradient_response)) ALLOCATE (delta_gradient_response(n, np, 3))
      IF (n > 0) THEN
         CPASSERT(ALL(ieee_is_finite(points)))
         point_bounds(:, 1) = MINVAL(points, DIM=2)
         point_bounds(:, 2) = MAXVAL(points, DIM=2)
      END IF
      DO q = 1, SIZE(coefficient_images, 2)
         IF (n == 0) CYCLE
         IF (.NOT. qs_upf_inverse_lattice_intersects(frame, point_bounds, ao_image - coefficient_images(:, q))) CYCLE
         CALL qs_upf_inverse_lattice_delta_fields(frame, points, ao_image - coefficient_images(:, q), delta, &
                                                  delta_gradient, delta_response, delta_gradient_response, &
                                                  point_response, atom_response, cell_response)
         CALL subtract_product(delta, coefficients(:, :, q), value)
         IF (derivative) THEN
            CALL subtract_product(delta_response, coefficients(:, :, q), response)
            CALL subtract_product(delta, coefficients_response(:, :, q), response)
         END IF
         DO axis = 1, 3
            IF (gradients) CALL subtract_product(delta_gradient(:, :, axis), coefficients(:, :, q), gradient(:, :, axis))
            IF (PRESENT(gradient_response)) THEN
               CALL subtract_product(delta_gradient_response(:, :, axis), coefficients(:, :, q), &
                                     gradient_response(:, :, axis))
               CALL subtract_product(delta_gradient(:, :, axis), coefficients_response(:, :, q), &
                                     gradient_response(:, :, axis))
            END IF
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_fields

! **************************************************************************************************
!> \brief Accumulate a field product, retaining independent value and response contributions.
!>        An exact zero left field requires no matrix product or temporary result.
!> \param left ...
!> \param right ...
!> \param RESULT ...
!> \param left_adjoint ...
!> \param right_adjoint ...
! **************************************************************************************************
   SUBROUTINE subtract_product(left, right, RESULT, left_adjoint, right_adjoint)
      COMPLEX(dp), INTENT(IN)                            :: left(:, :), right(:, :)
      COMPLEX(dp), INTENT(INOUT)                         :: result(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: left_adjoint, right_adjoint

      CHARACTER                                          :: transa, transb
      INTEGER                                            :: k, m, n, rk

      EXTERNAL zgemm

      transa = 'N'
      transb = 'N'
      IF (PRESENT(left_adjoint)) THEN
         IF (left_adjoint) transa = 'C'
      END IF
      IF (PRESENT(right_adjoint)) THEN
         IF (right_adjoint) transb = 'C'
      END IF
      m = SIZE(left, 1)
      k = SIZE(left, 2)
      IF (transa == 'C') THEN
         m = SIZE(left, 2)
         k = SIZE(left, 1)
      END IF
      n = SIZE(right, 2)
      rk = SIZE(right, 1)
      IF (transb == 'C') THEN
         n = SIZE(right, 1)
         rk = SIZE(right, 2)
      END IF
      CPASSERT(rk == k .AND. ALL(SHAPE(RESULT) == [m, n]))
      IF (m == 0 .OR. k == 0 .OR. n == 0) RETURN
      IF (ALL(left == CMPLX(0.0_dp, 0.0_dp, dp))) RETURN
      CALL zgemm(transa, transb, m, n, k, CMPLX(-1.0_dp, 0.0_dp, dp), left, SIZE(left, 1), right, SIZE(right, 1), &
                 CMPLX(1.0_dp, 0.0_dp, dp), RESULT, m)
   END SUBROUTINE subtract_product

! **************************************************************************************************
!> \brief Transpose the localized value and gradient maps to their coupled W_Q coefficients.
!>        Covectors use Re sum(conjg(G)*dfield). Point weights and any owner reductions
!>        belong to the caller. No phase, occupation or fitting weight is introduced here.
!> \param frame Original radial difference fields and geometry.
!> \param points ...
!> \param ao_image ...
!> \param coefficient_images ...
!> \param covector Value covector, indexed (point,requested AO).
!> \param coefficients_covector New local derivative, indexed (projector,requested AO,image).
!> \param gradient_covector Optional Cartesian gradient covector, axis last.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_field_adjoint(frame, points, ao_image, coefficient_images, &
                                                   covector, coefficients_covector, gradient_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: ao_image(3), coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: coefficients_covector(:, :, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: gradient_covector(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: delta(:, :), gradient(:, :, :)
      INTEGER                                            :: axis, n, np, q
      REAL(dp)                                           :: point_bounds(3, 2)

      CALL check_lattice_images(frame, coefficient_images)
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      CPASSERT(SIZE(points, 1) == 3 .AND. SIZE(covector, 1) == SIZE(points, 2))
      n = SIZE(points, 2)
      np = SIZE(frame%coefficients, 1)
      CPASSERT(SIZE(coefficients_covector, 1) == np)
      CPASSERT(SIZE(coefficients_covector, 2) == SIZE(covector, 2))
      CPASSERT(SIZE(coefficients_covector, 3) == SIZE(coefficient_images, 2))
      ALLOCATE (delta(n, np))
      IF (PRESENT(gradient_covector)) THEN
         CPASSERT(ALL(SHAPE(gradient_covector) == [n, SIZE(covector, 2), 3]))
         ALLOCATE (gradient(n, np, 3))
      END IF
      coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (n > 0) THEN
         CPASSERT(ALL(ieee_is_finite(points)))
         point_bounds(:, 1) = MINVAL(points, DIM=2)
         point_bounds(:, 2) = MAXVAL(points, DIM=2)
      END IF
      DO q = 1, SIZE(coefficient_images, 2)
         IF (n == 0) CYCLE
         IF (.NOT. qs_upf_inverse_lattice_intersects(frame, point_bounds, ao_image - coefficient_images(:, q))) CYCLE
         CALL qs_upf_inverse_lattice_delta_fields(frame, points, ao_image - coefficient_images(:, q), delta, gradient)
         CALL subtract_product(delta, covector, coefficients_covector(:, :, q), left_adjoint=.TRUE.)
         DO axis = 1, 3
            IF (.NOT. PRESENT(gradient_covector)) CYCLE
            CALL subtract_product(gradient(:, :, axis), gradient_covector(:, :, axis), &
                                  coefficients_covector(:, :, q), left_adjoint=.TRUE.)
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_field_adjoint

! **************************************************************************************************
!> \brief Return the explicit geometry covectors of a localized field at fixed coupled W.
!>        The field is gaussian_factor*chi_R-sum_Q Delta_(R-Q)*W_Q, with default factor one.
!>        The value covector contains the consumer's measure. Point, native-center and lattice
!>        outputs are owner-local real derivatives. Cell vectors vary at fixed Cartesian points
!>        and native centers. All physical translations retain their actual integer indices.
!>        The caller adds moving-point geometry and the defining inverse-coefficient response.
!> \param frame ...
!> \param points ...
!> \param ao_image ...
!> \param coefficient_images ...
!> \param coefficients Complete projector rows and selected AO columns of W_Q.
!> \param ao_range ...
!> \param covector Weighted complex value derivative, in (point,selected AO) order.
!> \param point_geometry New Cartesian point covector, in (axis,point) order.
!> \param atom_geometry New native Cartesian center covector, in (axis,atom) order.
!> \param cell_geometry New lattice covector, in (axis,cell vector) order.
!> \param gaussian_factor Optional fixed Gaussian multiplier, two for soft-plus-Gaussian fields.
!> \param workspace Optional original per-atom Gaussian scratch fields.
!> \param bare_gradient Optional unscaled Gaussian gradient from the matching forward evaluation.
!> \param coefficients_covector Optional coefficient derivative from the same difference fields.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_geometry_adjoint(frame, points, ao_image, coefficient_images, coefficients, &
                                                      ao_range, covector, point_geometry, atom_geometry, cell_geometry, &
                                                      gaussian_factor, workspace, bare_gradient, coefficients_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: ao_image(3), coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :, :)
      INTEGER, INTENT(IN)                                :: ao_range(2)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :)
      REAL(dp), INTENT(OUT)                              :: point_geometry(:, :), &
                                                            atom_geometry(:, :), &
                                                            cell_geometry(3, 3)
      REAL(dp), INTENT(IN), OPTIONAL                     :: gaussian_factor
      TYPE(gaussian_basis_workspace_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: workspace(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: bare_gradient(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coefficients_covector(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: delta(:, :), delta_covector(:, :), &
                                                            delta_gradient(:, :, :)
      INTEGER                                            :: atom, axis, center, first, image(3), j, &
                                                            last, n, nao, np, q
      REAL(dp)                                           :: point_bounds(3, 2), total
      REAL(dp), ALLOCATABLE                              :: point_component(:)

      CALL check_lattice_images(frame, coefficient_images)
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      CPASSERT(SIZE(points, 1) == 3)
      n = SIZE(points, 2)
      np = SIZE(frame%coefficients, 1)
      nao = ao_range(2) - ao_range(1) + 1
      CPASSERT(nao > 0 .AND. ao_range(1) > 0)
      CPASSERT(ao_range(2) <= SIZE(frame%gaussian, 2))
      CPASSERT(ALL(SHAPE(covector) == [n, nao]))
      IF (ANY(SHAPE(coefficients) /= [np, nao, SIZE(coefficient_images, 2)])) THEN
         CPABORT("Invalid lattice geometry coefficient dimensions")
      END IF
      CPASSERT(ALL(SHAPE(point_geometry) == SHAPE(points)))
      CPASSERT(ALL(SHAPE(atom_geometry) == SHAPE(frame%positions)))
      point_geometry = 0.0_dp
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      IF (PRESENT(coefficients_covector)) THEN
         CPASSERT(ALL(SHAPE(coefficients_covector) == SHAPE(coefficients)))
         coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      CALL qs_upf_inverse_lattice_gaussian_adjoint(frame, points, ao_image, ao_range, covector, &
                                                   point_geometry, atom_geometry, cell_geometry, gaussian_factor, workspace, &
                                                   bare_gradient)
      ALLOCATE (point_component(n))
      ALLOCATE (delta(n, np), delta_gradient(n, np, 3), delta_covector(n, np))
      IF (n > 0) THEN
         CPASSERT(ALL(ieee_is_finite(points)))
         point_bounds(:, 1) = MINVAL(points, DIM=2)
         point_bounds(:, 2) = MAXVAL(points, DIM=2)
      END IF
      DO q = 1, SIZE(coefficient_images, 2)
         IF (n == 0) CYCLE
         image = ao_image - coefficient_images(:, q)
         IF (.NOT. qs_upf_inverse_lattice_intersects(frame, point_bounds, image)) CYCLE
         CALL qs_upf_inverse_lattice_delta_fields(frame, points, image, delta, delta_gradient)
         IF (PRESENT(coefficients_covector)) THEN
            CALL subtract_product(delta, covector, coefficients_covector(:, :, q), left_adjoint=.TRUE.)
         END IF
         IF (ALL(delta_gradient == CMPLX(0.0_dp, 0.0_dp, dp))) CYCLE
         delta_covector = CMPLX(0.0_dp, 0.0_dp, dp)
         CALL subtract_product(covector, coefficients(:, :, q), delta_covector, right_adjoint=.TRUE.)
         DO center = 1, SIZE(frame%center_atoms)
            atom = frame%center_atoms(center)
            first = frame%projector_first(center)
            last = frame%projector_last(center)
            DO axis = 1, 3
               point_component(:) = REAL(SUM(CONJG(delta_covector(:, first:last))* &
                                             delta_gradient(:, first:last, axis), DIM=2), dp)
               point_geometry(axis, :) = point_geometry(axis, :) + point_component
               total = SUM(point_component)
               atom_geometry(axis, atom) = atom_geometry(axis, atom) - total
               DO j = 1, 3
                  cell_geometry(axis, j) = cell_geometry(axis, j) - total*REAL(image(j), dp)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_geometry_adjoint

! **************************************************************************************************
!> \brief Geometry transpose of one original Gaussian image, shared by local and coupled reconstructions.
!> \param frame Original Gaussian bases and Cartesian centers.
!> \param points Original integration points.
!> \param ao_image Physical Gaussian translation.
!> \param ao_range Original Gaussian columns.
!> \param covector Point-field energy derivative.
!> \param point_geometry Derivative with respect to the integration points.
!> \param atom_geometry Derivative with respect to Gaussian centers at fixed points.
!> \param cell_geometry Derivative of the physical Gaussian translation.
!> \param gaussian_factor Optional multiplier of the Gaussian field.
!> \param workspace Optional original per-atom Gaussian scratch fields.
!> \param bare_gradient Optional unscaled Gaussian gradient from the matching forward evaluation.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_gaussian_adjoint(frame, points, ao_image, ao_range, covector, &
                                                      point_geometry, atom_geometry, cell_geometry, gaussian_factor, &
                                                      workspace, bare_gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: ao_image(3), ao_range(2)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :)
      REAL(dp), INTENT(OUT)                              :: point_geometry(:, :), &
                                                            atom_geometry(:, :), &
                                                            cell_geometry(3, 3)
      REAL(dp), INTENT(IN), OPTIONAL                     :: gaussian_factor
      TYPE(gaussian_basis_workspace_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: workspace(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL, TARGET          :: bare_gradient(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: gaussian(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: gaussian_gradient(:, :, :)
      COMPLEX(dp), POINTER                               :: gradient(:, :, :)
      INTEGER                                            :: atom, axis, first, last, n, nao, &
                                                            single_image(3, 1), source_first, &
                                                            source_last
      REAL(dp)                                           :: factor, total
      REAL(dp), ALLOCATABLE                              :: point_component(:)
      TYPE(gaussian_basis_workspace_type), POINTER       :: scratch
      TYPE(gaussian_basis_workspace_type), TARGET        :: local_workspace

      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      n = SIZE(points, 2)
      nao = ao_range(2) - ao_range(1) + 1
      CPASSERT(nao > 0 .AND. ao_range(1) > 0)
      CPASSERT(ao_range(2) <= SIZE(frame%gaussian, 2))
      CPASSERT(ALL(SHAPE(covector) == [n, nao]))
      CPASSERT(ALL(SHAPE(point_geometry) == SHAPE(points)))
      CPASSERT(ALL(SHAPE(atom_geometry) == SHAPE(frame%positions)))
      IF (PRESENT(workspace)) THEN
         CPASSERT(SIZE(workspace) == SIZE(frame%bases))
      END IF
      IF (PRESENT(bare_gradient)) THEN
         CPASSERT(ALL(SHAPE(bare_gradient) == [n, nao, 3]))
      END IF
      point_geometry = 0.0_dp
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      factor = 1.0_dp
      IF (PRESENT(gaussian_factor)) factor = gaussian_factor
      ALLOCATE (point_component(n))
      single_image(:, 1) = ao_image
      DO atom = 1, SIZE(frame%bases)
         first = MAX(frame%ao_first(atom), ao_range(1))
         last = MIN(frame%ao_last(atom), ao_range(2))
         IF (last < first) CYCLE
         source_first = first - frame%ao_first(atom) + 1
         source_last = last - frame%ao_first(atom) + 1
         first = first - ao_range(1) + 1
         last = last - ao_range(1) + 1
         IF (PRESENT(bare_gradient)) THEN
            gradient => bare_gradient(:, first:last, :)
         ELSE
            ALLOCATE (gaussian(n, frame%bases(atom)%gto_basis_set%nsgf), &
                      gaussian_gradient(n, frame%bases(atom)%gto_basis_set%nsgf, 3))
            scratch => local_workspace
            IF (PRESENT(workspace)) scratch => workspace(atom)
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], gaussian, gaussian_gradient, &
                                                workspace=scratch)
            gradient => gaussian_gradient(:, source_first:source_last, :)
         END IF
         DO axis = 1, 3
            point_component(:) = factor*REAL(SUM(CONJG(covector(:, first:last))* &
                                                 gradient(:, :, axis), DIM=2), dp)
            point_geometry(axis, :) = point_geometry(axis, :) + point_component
            total = SUM(point_component)
            atom_geometry(axis, atom) = atom_geometry(axis, atom) - total
            cell_geometry(axis, :) = cell_geometry(axis, :) - total*REAL(ao_image, dp)
         END DO
         IF (ALLOCATED(gaussian)) DEALLOCATE (gaussian, gaussian_gradient)
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_gaussian_adjoint

! **************************************************************************************************
!> \brief Reject an image only when every original radial support misses the point bounding box.
!>        The box distance is a lower bound for the original pointwise squared-distance test.
!>        This preserves its exact zero fields and responses without scanning each point per image.
!> \param frame Original radial supports and geometry.
!> \param bounds Cartesian minima and maxima of the actual evaluation points.
!> \param image Physical integer translation.
!> \return Whether an original radial support may contain an evaluation point.
! **************************************************************************************************
   FUNCTION qs_upf_inverse_lattice_intersects(frame, bounds, image) RESULT(intersects)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: bounds(3, 2)
      INTEGER, INTENT(IN)                                :: image(3)
      LOGICAL                                            :: intersects

      INTEGER                                            :: atom, center, kind
      REAL(dp)                                           :: distance(3), position(3), translation(3)

      intersects = .FALSE.
      translation = MATMUL(frame%cell, REAL(image, dp))
      DO center = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         position = frame%positions(:, atom) + translation
         distance = MAX(bounds(:, 1) - position, position - bounds(:, 2), 0.0_dp)
         IF (.NOT. (SUM(distance**2) >= frame%delta_cache(kind)%radius**2)) THEN
            intersects = .TRUE.
            RETURN
         END IF
      END DO
   END FUNCTION qs_upf_inverse_lattice_intersects

! **************************************************************************************************
!> \brief Evaluate all original Delta columns at one unphased physical image.
!> \param frame ...
!> \param points ...
!> \param image ...
!> \param value ...
!> \param gradient ...
!> \param response ...
!> \param gradient_response ...
!> \param point_response ...
!> \param atom_response ...
!> \param cell_response ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_delta_fields(frame, points, image, value, gradient, response, gradient_response, &
                                                  point_response, atom_response, cell_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      INTEGER, INTENT(IN)                                :: image(3)
      COMPLEX(dp), INTENT(OUT)                           :: value(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: gradient(:, :, :), response(:, :), &
                                                            gradient_response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3)

      INTEGER                                            :: atom, center, first, kind, last, point, &
                                                            single_image(3, 1)
      LOGICAL                                            :: intersects
      REAL(dp)                                           :: position(3), radius_squared

      single_image(:, 1) = image
      value = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(gradient)) gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(response)) response = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(gradient_response)) gradient_response = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         ! Use the original radial evaluator's exact support test before allocating its work arrays.
         ! Values and geometry responses outside that same support are identically zero.
         position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(image, dp))
         radius_squared = frame%delta_cache(kind)%radius**2
         intersects = .FALSE.
         DO point = 1, SIZE(points, 2)
            IF (.NOT. (SUM((points(:, point) - position)**2) >= radius_squared)) THEN
               intersects = .TRUE.
               EXIT
            END IF
         END DO
         IF (.NOT. intersects) CYCLE
         IF (PRESENT(response)) THEN
            IF (PRESENT(gradient_response)) THEN
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), frame%cell, &
                                               single_image, [0.0_dp, 0.0_dp, 0.0_dp], value(:, first:last), &
                                               gradient(:, first:last, :), response(:, first:last), &
                                               gradient_response(:, first:last, :), point_response, &
                                               atom_response(:, atom), cell_response)
            ELSE IF (PRESENT(gradient)) THEN
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), frame%cell, &
                                               single_image, [0.0_dp, 0.0_dp, 0.0_dp], value(:, first:last), &
                                               gradient=gradient(:, first:last, :), response=response(:, first:last), &
                                               points_response=point_response, center_response=atom_response(:, atom), &
                                               cell_response=cell_response)
            ELSE
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), frame%cell, &
                                               single_image, [0.0_dp, 0.0_dp, 0.0_dp], value(:, first:last), &
                                               response=response(:, first:last), points_response=point_response, &
                                               center_response=atom_response(:, atom), cell_response=cell_response)
            END IF
         ELSE
            IF (PRESENT(gradient)) THEN
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), frame%cell, &
                                               single_image, [0.0_dp, 0.0_dp, 0.0_dp], value(:, first:last), &
                                               gradient=gradient(:, first:last, :))
            ELSE
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), frame%cell, &
                                               single_image, [0.0_dp, 0.0_dp, 0.0_dp], value(:, first:last))
            END IF
         END IF
      END DO
   END SUBROUTINE qs_upf_inverse_lattice_delta_fields

! **************************************************************************************************
!> \brief Require distinct physical coefficient images in the original periodic subspace.
!> \param frame ...
!> \param images ...
! **************************************************************************************************
   SUBROUTINE check_lattice_images(frame, images)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: images(:, :)

      INTEGER                                            :: i, n
      INTEGER, ALLOCATABLE                               :: ordered(:, :), permutation(:)
      LOGICAL                                            :: ordered_sequence

      CPASSERT(.NOT. frame%atom_local)
      CPASSERT(SIZE(images, 1) == 3 .AND. SIZE(images, 2) > 0)
      n = SIZE(images, 2)
      DO i = 1, n
         CPASSERT(ALL(images(:, i)*frame%periodicity == images(:, i)))
      END DO
      IF (n == 1) RETURN
      ! Physical image boxes are ordered by z, then y, then x. Check those without allocating.
      ordered_sequence = .TRUE.
      DO i = 2, n
         ordered_sequence = images(3, i) > images(3, i - 1) .OR. &
                            (images(3, i) == images(3, i - 1) .AND. &
                             (images(2, i) > images(2, i - 1) .OR. &
                              (images(2, i) == images(2, i - 1) .AND. &
                               images(1, i) > images(1, i - 1))))
         IF (.NOT. ordered_sequence) EXIT
      END DO
      IF (ordered_sequence) RETURN
      ! Sort a private copy. The caller's coefficient/image correspondence is unchanged.
      ALLOCATE (ordered(3, n), permutation(n))
      ordered(:, :) = images
      CALL sort(ordered, 1, n, 1, 3, permutation)
      DO i = 2, n
         CPASSERT(ANY(ordered(:, i) /= ordered(:, i - 1)))
      END DO
   END SUBROUTINE check_lattice_images

! **************************************************************************************************
!> \brief Resolve the finite-image defining polynomial and its joint geometry response.
!>        Point fields are streamed. Full original projector matrices and all AO columns are
!>        retained. Matrices are reduced over the original point communicator after accumulation.
!> \param frame Original coupled inverse frame and its unchanged point measure and field images.
!> \param kernel_images New distinct image differences, shared by C_Q and B_Q.
!> \param coupling New original C_Q, without the identity.
!> \param overlaps New original B_Q.
!> \param coupling_response Optional new dC_Q.
!> \param overlaps_response Optional new dB_Q, required together with dC_Q and all geometry inputs.
!> \param point_response Optional physical point displacement.
!> \param atom_response Optional physical atom displacement.
!> \param cell_response Optional cell displacement at fixed reduced wave vector.
!> \param weights_response Optional response of the original point measure.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_kernel(frame, kernel_images, coupling, overlaps, &
                                            coupling_response, overlaps_response, point_response, &
                                            atom_response, cell_response, weights_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: kernel_images(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: coupling(:, :, :), overlaps(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: coupling_response(:, :, :), &
                                                            overlaps_response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), atom_response(:, :), &
                                                            cell_response(3, 3), weights_response(:)

      COMPLEX(dp), ALLOCATABLE :: beta(:, :), delta(:, :), gaussian(:, :), left(:, :), pair_c(:, :), pair_b(:, :), &
                                  dbeta(:, :), ddelta(:, :), dgaussian(:, :), dleft(:, :)
      INTEGER                                            :: i, image(3), image_count, j, n, nao, &
                                                            np, nq, q
      INTEGER, ALLOCATABLE                               :: differences(:, :), pair_index(:, :)
      LOGICAL                                            :: derivative

      CPASSERT(.NOT. frame%atom_local)
      derivative = PRESENT(coupling_response)
      CPASSERT(derivative .EQV. PRESENT(overlaps_response))
      IF (derivative) THEN
         CPASSERT(PRESENT(point_response))
         CPASSERT(PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response))
         CPASSERT(PRESENT(weights_response))
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(frame%points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         CPASSERT(SIZE(weights_response) == SIZE(frame%weights))
      END IF
      np = SIZE(frame%beta, 2)
      nao = SIZE(frame%gaussian, 2)
      n = SIZE(frame%weights)
      image_count = SIZE(frame%images, 2)
      IF (ALLOCATED(frame%defining_atom_grids)) THEN
         ALLOCATE (kernel_images, SOURCE=frame%images)
         ALLOCATE (coupling(np, np, image_count), overlaps(np, nao, image_count))
         IF (derivative) THEN
            ALLOCATE (coupling_response(np, np, image_count), overlaps_response(np, nao, image_count))
         END IF
         DO q = 1, image_count
            IF (derivative) THEN
               CALL qs_upf_inverse_centered_pairs(frame, coupling(:, :, q), overlaps(:, :, q), &
                                                  coupling_response(:, :, q), overlaps_response(:, :, q), &
                                                  atom_response, cell_response, [0.0_dp, 0.0_dp, 0.0_dp], kernel_images(:, q))
            ELSE
               CALL qs_upf_inverse_centered_pairs(frame, coupling(:, :, q), overlaps(:, :, q), image=kernel_images(:, q))
            END IF
         END DO
         RETURN
      END IF
      ALLOCATE (differences(3, image_count**2), pair_index(image_count, image_count))
      nq = 0
      DO i = 1, image_count
         DO j = 1, image_count
            image = frame%images(:, j) - frame%images(:, i)
            q = 1
            DO WHILE (q <= nq)
               IF (ALL(differences(:, q) == image)) EXIT
               q = q + 1
            END DO
            IF (q > nq) THEN
               nq = nq + 1
               differences(:, nq) = image
            END IF
            pair_index(j, i) = q
         END DO
      END DO
      ALLOCATE (kernel_images, SOURCE=differences(:, :nq))
      ALLOCATE (coupling(np, np, nq), overlaps(np, nao, nq), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      ALLOCATE (beta(n, np), left(n, np), delta(n, np), gaussian(n, nao), pair_c(np, np), pair_b(np, nao))
      IF (derivative) THEN
         ALLOCATE (coupling_response(np, np, nq), overlaps_response(np, nao, nq), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
         ALLOCATE (dbeta(n, np), dleft(n, np), ddelta(n, np), dgaussian(n, nao))
      END IF
      DO i = 1, image_count
         CALL original_fields(frame%images(:, i), projector_only=.TRUE.)
         left(:, :) = beta
         IF (derivative) dleft(:, :) = dbeta
         ! Compact original projectors outside their support contribute exactly zero.
         ! A zero value with a nonzero supplied response must still be retained.
         IF (derivative) THEN
            IF (.NOT. ANY(left /= 0.0_dp) .AND. .NOT. ANY(dleft /= 0.0_dp)) CYCLE
         ELSE
            IF (.NOT. ANY(left /= 0.0_dp)) CYCLE
         END IF
         DO j = 1, image_count
            CALL original_fields(frame%images(:, j), projector_only=.FALSE.)
            q = pair_index(j, i)
            CALL upf_inverse_pair(left, delta, frame%weights, pair_c)
            CALL upf_inverse_pair(left, gaussian, frame%weights, pair_b)
            coupling(:, :, q) = coupling(:, :, q) + pair_c
            overlaps(:, :, q) = overlaps(:, :, q) + pair_b
            IF (derivative) THEN
               CALL upf_inverse_pair_response(left, delta, frame%weights, dleft, ddelta, weights_response, pair_c)
               CALL upf_inverse_pair_response(left, gaussian, frame%weights, dleft, dgaussian, weights_response, pair_b)
               coupling_response(:, :, q) = coupling_response(:, :, q) + pair_c
               overlaps_response(:, :, q) = overlaps_response(:, :, q) + pair_b
            END IF
         END DO
      END DO
      DO q = 1, nq
         CALL frame%point_comm%sum(coupling(:, :, q))
         CALL frame%point_comm%sum(overlaps(:, :, q))
         IF (derivative) THEN
            CALL frame%point_comm%sum(coupling_response(:, :, q))
            CALL frame%point_comm%sum(overlaps_response(:, :, q))
         END IF
      END DO

   CONTAINS

! **************************************************************************************************
!> \brief Evaluate original unphased fields at one physical image, using native column order.
!> \param physical_image ...
!> \param projector_only Evaluate the left projectors or the right difference/Gaussian fields.
! **************************************************************************************************
      SUBROUTINE original_fields(physical_image, projector_only)
         INTEGER, INTENT(IN)                                :: physical_image(3)
         LOGICAL, INTENT(IN)                                :: projector_only

         INTEGER                                            :: atom, center, first, kind, last, &
                                                               single_image(3, 1)

         single_image(:, 1) = physical_image
         DO atom = 1, SIZE(frame%bases)
            IF (projector_only) EXIT
            first = frame%ao_first(atom)
            last = frame%ao_last(atom)
            IF (derivative) THEN
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points, &
                            frame%positions(:, atom), frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], gaussian(:, first:last), &
                                                   response=dgaussian(:, first:last), point_response=point_response, &
                                                   center_response=atom_response(:, atom), cell_response=cell_response)
            ELSE
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points, &
                              frame%positions(:, atom), frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], gaussian(:, first:last))
            END IF
         END DO
         DO center = 1, SIZE(frame%center_atoms)
            atom = frame%center_atoms(center)
            kind = frame%center_kinds(center)
            first = frame%projector_first(center)
            last = frame%projector_last(center)
            IF (projector_only .AND. derivative) THEN
               CALL upf_radial_fields_periodic(frame%beta_cache(kind), frame%points, frame%positions(:, atom), &
                                               frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], beta(:, first:last), &
                                               response=dbeta(:, first:last), points_response=point_response, &
                                               center_response=atom_response(:, atom), cell_response=cell_response)
            ELSE IF (derivative) THEN
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), frame%points, frame%positions(:, atom), &
                                               frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], delta(:, first:last), &
                                               response=ddelta(:, first:last), points_response=point_response, &
                                               center_response=atom_response(:, atom), cell_response=cell_response)
            ELSE IF (projector_only) THEN
               CALL upf_radial_fields_periodic(frame%beta_cache(kind), frame%points, frame%positions(:, atom), &
                                               frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], beta(:, first:last))
            ELSE
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), frame%points, frame%positions(:, atom), &
                                               frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], delta(:, first:last))
            END IF
         END DO
      END SUBROUTINE original_fields
   END SUBROUTINE qs_upf_inverse_lattice_kernel

! **************************************************************************************************
!> \brief Transpose the original physical-image defining integrals into geometry and measure.
!>        Uses Re sum(conjg(G_C)*dC+conjg(G_B)*dB), with complete projector and AO matrices.
!>        Both original fields and their actual image indices are differentiated. Point and
!>        weight outputs belong to local quadrature rows. All center and cell outputs are
!>        point-owner local too. The caller reduces their complete energy contraction once.
!>        Cell derivatives hold Cartesian points and native centers fixed. Moving-point and
!>        integration-measure responses are returned separately, without division by weights.
!> \param frame Original fields, distributed quadrature and physical image domain.
!> \param kernel_images Distinct physical differences including every original image pair.
!> \param coupling_covector Complete original C_Q energy derivative in kernel-image order.
!> \param overlaps_covector Complete original B_Q energy derivative in the same order.
!> \param point_geometry New owner-local Cartesian point derivative.
!> \param atom_geometry New owner-local native Cartesian center derivative.
!> \param cell_geometry New owner-local lattice derivative at fixed Cartesian coordinates.
!> \param weights_covector New owner-local derivative of each original quadrature weight.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_lattice_kernel_adjoint(frame, kernel_images, coupling_covector, overlaps_covector, &
                                                    point_geometry, atom_geometry, cell_geometry, weights_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: kernel_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coupling_covector(:, :, :), &
                                                            overlaps_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: point_geometry(:, :), atom_geometry(:, :), &
                                                            cell_geometry(3, 3), weights_covector(:)

      COMPLEX(dp), ALLOCATABLE :: beta(:, :), beta_gradient(:, :, :), delta(:, :), delta_gradient(:, :, :), &
                                  gaussian(:, :), gaussian_gradient(:, :, :), g_beta(:, :), g_delta(:, :), g_gaussian(:, :)
      INTEGER                                            :: atom, center, first, i, image(3), j, &
                                                            kind, last, n, nao, np, point, q, &
                                                            single_image(3, 1)

      CALL check_lattice_images(frame, kernel_images)
      np = SIZE(frame%beta, 2)
      nao = SIZE(frame%gaussian, 2)
      n = SIZE(frame%weights)
      IF (ANY(SHAPE(coupling_covector) /= [np, np, SIZE(kernel_images, 2)]) .OR. &
          ANY(SHAPE(overlaps_covector) /= [np, nao, SIZE(kernel_images, 2)])) THEN
         CPABORT("Invalid defining lattice covector dimensions")
      END IF
      CPASSERT(ALL(SHAPE(point_geometry) == SHAPE(frame%points)))
      CPASSERT(ALL(SHAPE(atom_geometry) == SHAPE(frame%positions)))
      CPASSERT(SIZE(weights_covector) == n)
      point_geometry = 0.0_dp
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      weights_covector = 0.0_dp
      IF (ALLOCATED(frame%defining_atom_grids)) THEN
         CALL centered_kernel_adjoint(frame, kernel_images, coupling_covector, overlaps_covector, atom_geometry, cell_geometry)
         RETURN
      END IF
      ALLOCATE (beta(n, np), beta_gradient(n, np, 3), delta(n, np), delta_gradient(n, np, 3), &
                gaussian(n, nao), gaussian_gradient(n, nao, 3), &
                g_beta(n, np), g_delta(n, np), g_gaussian(n, nao))
      DO i = 1, SIZE(frame%images, 2)
         single_image(:, 1) = frame%images(:, i)
         DO center = 1, SIZE(frame%center_atoms)
            atom = frame%center_atoms(center)
            kind = frame%center_kinds(center)
            first = frame%projector_first(center)
            last = frame%projector_last(center)
            CALL upf_radial_fields_periodic(frame%beta_cache(kind), frame%points, frame%positions(:, atom), &
                                            frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], beta(:, first:last), &
                                            gradient=beta_gradient(:, first:last, :))
         END DO
         ! Outside every compact projector support, both the defining integrals and
         ! all geometry/measure derivatives vanish. Values alone do not suffice
         ! here, since a zero field can still have a nonzero spatial derivative.
         IF (ALL(beta == CMPLX(0.0_dp, 0.0_dp, dp)) .AND. &
             ALL(beta_gradient == CMPLX(0.0_dp, 0.0_dp, dp))) CYCLE
         DO j = 1, SIZE(frame%images, 2)
            image = frame%images(:, j) - frame%images(:, i)
            q = 1
            DO WHILE (q <= SIZE(kernel_images, 2))
               IF (ALL(kernel_images(:, q) == image)) EXIT
               q = q + 1
            END DO
            IF (q > SIZE(kernel_images, 2)) THEN
               CPABORT("Missing original defining lattice image difference")
            END IF
            CALL qs_upf_inverse_lattice_delta_fields(frame, frame%points, frame%images(:, j), delta, delta_gradient)
            single_image(:, 1) = frame%images(:, j)
            DO atom = 1, SIZE(frame%bases)
               first = frame%ao_first(atom)
               last = frame%ao_last(atom)
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points, &
                                                   frame%positions(:, atom), frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], &
                                                   gaussian(:, first:last), gaussian_gradient(:, first:last, :))
            END DO
            g_delta(:, :) = MATMUL(beta, coupling_covector(:, :, q))
            g_gaussian(:, :) = MATMUL(beta, overlaps_covector(:, :, q))
            weights_covector(:) = weights_covector + REAL(SUM(CONJG(g_delta)*delta, DIM=2) + &
                                                          SUM(CONJG(g_gaussian)*gaussian, DIM=2), dp)
            g_beta(:, :) = MATMUL(delta, CONJG(TRANSPOSE(coupling_covector(:, :, q)))) + &
                           MATMUL(gaussian, CONJG(TRANSPOSE(overlaps_covector(:, :, q))))
            DO point = 1, n
               g_beta(point, :) = frame%weights(point)*g_beta(point, :)
               g_delta(point, :) = frame%weights(point)*g_delta(point, :)
               g_gaussian(point, :) = frame%weights(point)*g_gaussian(point, :)
            END DO
            DO center = 1, SIZE(frame%center_atoms)
               atom = frame%center_atoms(center)
               first = frame%projector_first(center)
               last = frame%projector_last(center)
               CALL field_geometry(g_beta(:, first:last), beta_gradient(:, first:last, :), atom, frame%images(:, i))
               CALL field_geometry(g_delta(:, first:last), delta_gradient(:, first:last, :), atom, frame%images(:, j))
            END DO
            DO atom = 1, SIZE(frame%bases)
               first = frame%ao_first(atom)
               last = frame%ao_last(atom)
               CALL field_geometry(g_gaussian(:, first:last), gaussian_gradient(:, first:last, :), atom, frame%images(:, j))
            END DO
         END DO
      END DO

   CONTAINS

! **************************************************************************************************
!> \brief Contract one weighted field covector with its original Cartesian gradients.
!> \param covector ...
!> \param gradient ...
!> \param atom ...
!> \param image ...
! **************************************************************************************************
      SUBROUTINE field_geometry(covector, gradient, atom, image)
         COMPLEX(dp), INTENT(IN)                            :: covector(:, :), gradient(:, :, :)
         INTEGER, INTENT(IN)                                :: atom, image(3)

         INTEGER                                            :: axis
         REAL(dp)                                           :: component(n), total

         DO axis = 1, 3
            component(:) = REAL(SUM(CONJG(covector)*gradient(:, :, axis), DIM=2), dp)
            point_geometry(axis, :) = point_geometry(axis, :) + component
            total = SUM(component)
            atom_geometry(axis, atom) = atom_geometry(axis, atom) - total
            cell_geometry(axis, :) = cell_geometry(axis, :) - total*REAL(image, dp)
         END DO
      END SUBROUTINE field_geometry
   END SUBROUTINE qs_upf_inverse_lattice_kernel_adjoint
! **************************************************************************************************
!> \brief Unfold each Bloch projector bra to its home atom's quadrature.
!>        The Gaussian and difference-wave kets retain all periodic images and interatomic
!>        couplings. The home offsets and weights are Cartesian and fixed under strain.
!>        The defining overlap is independent of the uniform density grid.
!> \param frame Original projector, Gaussian and difference-wave fields.
!> \param coupling Original beta-Delta integrals without the identity.
!> \param overlaps Original beta-Gaussian integrals.
!> \param coupling_response Joint geometry response of the beta-Delta integrals.
!> \param overlaps_response Joint geometry response of the beta-Gaussian integrals.
!> \param atom_response Physical atom motion, including motion of the projector quadrature.
!> \param cell_response Physical lattice response at fixed home offsets.
!> \param reduced_k_response Motion of the reduced Bloch vector.
!> \param image A single unphased ket image for the equivalent real-space convolution.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_centered_pairs(frame, coupling, overlaps, coupling_response, overlaps_response, &
                                            atom_response, cell_response, reduced_k_response, image)
      TYPE(qs_upf_inverse_type), INTENT(IN), TARGET      :: frame
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coupling(:, :), overlaps(:, :), &
                                                            coupling_response(:, :), overlaps_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3), reduced_k_response(3)
      INTEGER, INTENT(IN), OPTIONAL                      :: image(3)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), delta(:, :), ddelta(:, :), &
                                                            pair_b(:, :), pair_k(:, :)
      INTEGER                                            :: atom, basis_atom, center, first, im, ir, kind, last, &
                                                            na, nao, ni, nproj, other, other_atom, p, q
      INTEGER, TARGET                                    :: single_image(3, 1)
      INTEGER, ALLOCATABLE                              :: image_counts(:)
      INTEGER, ALLOCATABLE, TARGET                       :: supported_images(:, :, :)
      INTEGER, POINTER                                   :: images(:, :), ket_images(:, :)
      LOGICAL                                            :: derivative, includes_home, shared_response, values
      REAL(dp), ALLOCATABLE                              :: angular_weights(:), directions(:, :), motion(:, :), &
                                                            points(:, :), radial_beta(:), translations(:, :), weights(:)
      REAL(dp)                                           :: bra_radius, distance(3), ket_radius, wavevector(3)
      TYPE(grid_atom_type), POINTER                      :: grid

      values = PRESENT(coupling)
      derivative = PRESENT(coupling_response)
      wavevector = frame%reduced_k
      images => frame%images
      IF (PRESENT(image)) THEN
         single_image(:, 1) = image
         images => single_image
         wavevector = 0.0_dp
      END IF
      ALLOCATE (image_counts(SIZE(frame%center_atoms)), &
                supported_images(3, SIZE(images, 2), SIZE(frame%center_atoms)), &
                translations(3, SIZE(images, 2)))
      DO im = 1, SIZE(images, 2)
         translations(:, im) = MATMUL(frame%cell, REAL(images(:, im), dp))
      END DO
      includes_home = ANY(ALL(images == 0, DIM=1))
      IF (values) THEN
         coupling = CMPLX(0.0_dp, 0.0_dp, dp)
         overlaps = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      shared_response = .FALSE.
      IF (derivative) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(PRESENT(reduced_k_response))
         shared_response = ANY(cell_response /= 0.0_dp) .OR. ANY(reduced_k_response /= 0.0_dp)
         coupling_response = CMPLX(0.0_dp, 0.0_dp, dp)
         overlaps_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      DO center = frame%point_comm%mepos + 1, SIZE(frame%center_atoms), frame%point_comm%num_pe
         atom = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         grid => frame%defining_atom_grids(kind)%grid
         CPASSERT(ASSOCIATED(grid))
         CALL centered_grid(frame%defining_atom_grids(kind), directions, angular_weights)
         na = SIZE(angular_weights)
         ALLOCATE (points(3, na), weights(na), radial_beta(last - first + 1), &
                   beta(na, last - first + 1), delta(na, nproj), &
                   pair_b(last - first + 1, nao), pair_k(last - first + 1, nproj))
         IF (derivative) THEN
            ALLOCATE (motion(3, na), ddelta(na, nproj))
            motion(:, :) = SPREAD(atom_response(:, atom), 2, na)
         END IF
         ! B uses the original radial weights and the analytic Gaussian angular integrals.
         DO basis_atom = 1, SIZE(frame%bases)
            ! A common translation leaves the overlap unchanged at fixed cell and reduced k.
            IF (.NOT. values .AND. derivative .AND. .NOT. shared_response) THEN
               IF (ALL(atom_response(:, basis_atom) == atom_response(:, atom))) CYCLE
            END IF
            p = frame%ao_first(basis_atom)
            q = frame%ao_last(basis_atom)
            ASSOCIATE (basis => frame%bases(basis_atom)%gto_basis_set, raw => frame%defining_atom_grids(kind)%projectors)
               IF (derivative) THEN
                  CALL upf_projector_gaussian_overlap(basis, raw, frame%positions(:, atom), frame%positions(:, basis_atom), &
                                               frame%cell, images, wavevector, pair_b(:, p:q), overlaps_response(first:last, p:q), &
                                            atom_response(:, atom), atom_response(:, basis_atom), cell_response, reduced_k_response)
               ELSE
                  CALL upf_projector_gaussian_overlap(basis, raw, frame%positions(:, atom), frame%positions(:, basis_atom), &
                                                      frame%cell, images, wavevector, pair_b(:, p:q))
               END IF
            END ASSOCIATE
            IF (values) overlaps(first:last, p:q) = pair_b(:, p:q)
         END DO
         ! The home block uses the same radial integral as the local inverse.
         ! Its atom, cell and Bloch-vector derivatives are zero.
         IF (values .AND. includes_home) THEN
            coupling(first:last, first:last) = frame%defining_atom_grids(kind)%home_coupling
         END IF
         bra_radius = frame%beta_cache(kind)%radius
         image_counts = 0
         DO other = 1, SIZE(frame%center_atoms)
            other_atom = frame%center_atoms(other)
            ket_radius = frame%delta_cache(frame%center_kinds(other))%radius
            IF (ket_radius <= 0.0_dp) CYCLE
            IF (.NOT. values .AND. derivative .AND. .NOT. shared_response) THEN
               IF (ALL(atom_response(:, other_atom) == atom_response(:, atom))) CYCLE
            END IF
            ni = 0
            DO im = 1, SIZE(images, 2)
               IF (other == center .AND. ALL(images(:, im) == 0)) CYCLE
               ! Disjoint compact radial supports contribute neither a value nor a first derivative.
               distance = frame%positions(:, atom) - (frame%positions(:, other_atom) + translations(:, im))
               IF (SUM(distance**2) > (bra_radius + ket_radius)**2) CYCLE
               ni = ni + 1
               supported_images(:, ni, other) = images(:, im)
            END DO
            image_counts(other) = ni
         END DO
         DO ir = 1, MERGE(grid%nr, 0, ANY(image_counts > 0))
            IF (grid%rad(ir) >= bra_radius) CYCLE
            CALL centered_shell(frame, center, grid%rad(ir), directions, points, beta, radial_beta)
            weights(:) = grid%wr(ir)*angular_weights
            DO other = 1, SIZE(frame%center_atoms)
               p = frame%projector_first(other)
               q = frame%projector_last(other)
               ni = image_counts(other)
               IF (ni == 0) THEN
                  IF (values) delta(:, p:q) = CMPLX(0.0_dp, 0.0_dp, dp)
                  IF (derivative) ddelta(:, p:q) = CMPLX(0.0_dp, 0.0_dp, dp)
                  CYCLE
               END IF
               ket_images => supported_images(:, :ni, other)
               ASSOCIATE (field => frame%delta_cache(frame%center_kinds(other)), other_atom => frame%center_atoms(other))
                  IF (derivative) THEN
                     IF (shared_response .OR. ANY(atom_response(:, other_atom) /= atom_response(:, atom))) THEN
                        CALL upf_radial_fields_periodic(field, points, frame%positions(:, other_atom), frame%cell, &
                                                        ket_images, wavevector, delta(:, p:q), response=ddelta(:, p:q), &
                                                        points_response=motion, center_response=atom_response(:, other_atom), &
                                                        cell_response=cell_response, reduced_k_response=reduced_k_response)
                        CYCLE
                     END IF
                     ddelta(:, p:q) = CMPLX(0.0_dp, 0.0_dp, dp)
                  END IF
                  IF (values) THEN
                     CALL upf_radial_fields_periodic(field, points, frame%positions(:, other_atom), frame%cell, &
                                                     ket_images, wavevector, delta(:, p:q))
                  END IF
               END ASSOCIATE
            END DO
            IF (values) THEN
               CALL upf_inverse_pair(beta, delta, weights, pair_k)
               coupling(first:last, :) = coupling(first:last, :) + pair_k
            END IF
            IF (derivative) THEN
               CALL upf_inverse_pair(beta, ddelta, weights, pair_k)
               coupling_response(first:last, :) = coupling_response(first:last, :) + pair_k
            END IF
         END DO
         DEALLOCATE (directions, angular_weights, points, weights, radial_beta, beta, delta, pair_b, pair_k)
         IF (derivative) DEALLOCATE (motion, ddelta)
      END DO
      IF (values) THEN
         CALL frame%point_comm%sum(overlaps)
         CALL frame%point_comm%sum(coupling)
      END IF
      IF (derivative) THEN
         CALL frame%point_comm%sum(overlaps_response)
         CALL frame%point_comm%sum(coupling_response)
      END IF
   END SUBROUTINE qs_upf_inverse_centered_pairs

! **************************************************************************************************
!> \brief Kinetic overlap of compact difference waves on distinct centers or images.
!>        The home bra and its quadrature move together. Both bra quadratures enter the
!>        Hermitian average, including for a pair of periodic images of the same atom.
!> \param frame Coupled inverse with the native atom-centered quadratures.
!> \param matrix Intercenter part of the Bloch difference-wave kinetic matrix.
!> \param response Optional joint derivative of the same finite quadrature.
!> \param atom_response Cartesian atom displacements.
!> \param cell_response Lattice displacement at fixed Cartesian home offsets.
!> \param reduced_k_response Displacement of the reduced Bloch vector.
!> \param kinds Native kind grids when the defining projection uses the uniform grid.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_cross_kinetic(frame, matrix, response, atom_response, cell_response, reduced_k_response, kinds)
      TYPE(qs_upf_inverse_type), INTENT(IN), TARGET      :: frame
      COMPLEX(dp), INTENT(OUT)                           :: matrix(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      TYPE(qs_kind_type), INTENT(IN), OPTIONAL           :: kinds(:)

      COMPLEX(dp), ALLOCATABLE                           :: bra(:, :, :), dket(:, :, :), &
                                                            ket(:, :, :), pair(:, :), value(:, :)
      INTEGER                                            :: a, axis, b, ia, image, ir, ka, kb, na, &
                                                            ni, p, q, u, v
      INTEGER, ALLOCATABLE                               :: images(:, :)
      REAL(dp)                                           :: displacement(3), radius, radius_sum
      REAL(dp), ALLOCATABLE                              :: angular_weights(:), directions(:, :), &
                                                            gradient(:, :), motion(:, :), &
                                                            points(:, :), scratch(:), weights(:)
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(qs_upf_inverse_atom_grid_ref_type), POINTER   :: rule
      TYPE(qs_upf_inverse_atom_grid_ref_type), TARGET    :: borrowed

      CPASSERT(ALLOCATED(frame%defining_atom_grids) .OR. PRESENT(kinds))
      IF (PRESENT(response)) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(PRESENT(reduced_k_response))
         response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      matrix = CMPLX(0.0_dp, 0.0_dp, dp)
      ALLOCATE (images(3, SIZE(frame%images, 2)))
      DO a = 1, SIZE(frame%center_atoms)
         ka = frame%center_kinds(a)
         radius = frame%delta_cache(ka)%radius
         IF (radius <= 0.0_dp) CYCLE
         p = frame%projector_first(a)
         q = frame%projector_last(a)
         IF (ALLOCATED(frame%defining_atom_grids)) THEN
            rule => frame%defining_atom_grids(ka)
         ELSE
            CALL get_qs_kind(kinds(ka), grid_atom=borrowed%grid)
            CPASSERT(ASSOCIATED(borrowed%grid))
            IF (ALLOCATED(frame%center_rotations)) THEN
               CALL qs_upf_atom_angular_average(borrowed%grid, frame%center_rotations, &
                                                borrowed%directions, borrowed%angular_weights)
            END IF
            rule => borrowed
         END IF
         grid => rule%grid
         CALL centered_grid(rule, directions, angular_weights)
         na = SIZE(angular_weights)
         ALLOCATE (bra(na, q - p + 1, 3), gradient(3, q - p + 1), scratch(q - p + 1), &
                   points(3, na), weights(na))
         IF (PRESENT(response)) THEN
            ALLOCATE (motion(3, na))
            motion(:, :) = SPREAD(atom_response(:, frame%center_atoms(a)), 2, na)
         END IF
         DO b = 1, SIZE(frame%center_atoms)
            kb = frame%center_kinds(b)
            IF (frame%delta_cache(kb)%radius <= 0.0_dp) CYCLE
            radius_sum = radius + frame%delta_cache(kb)%radius
            ni = 0
            DO image = 1, SIZE(frame%images, 2)
               IF (a == b .AND. ALL(frame%images(:, image) == 0)) CYCLE
               displacement = frame%positions(:, frame%center_atoms(a)) - frame%positions(:, frame%center_atoms(b)) - &
                              MATMUL(frame%cell, REAL(frame%images(:, image), dp))
               IF (SUM(displacement**2) >= radius_sum**2) CYCLE
               ni = ni + 1
               images(:, ni) = frame%images(:, image)
            END DO
            IF (ni == 0) CYCLE
            u = frame%projector_first(b)
            v = frame%projector_last(b)
            ALLOCATE (value(na, v - u + 1), ket(na, v - u + 1, 3), pair(q - p + 1, v - u + 1))
            IF (PRESENT(response)) ALLOCATE (dket, MOLD=ket)
            DO ir = 1, grid%nr
               IF (grid%rad(ir) >= radius) CYCLE
               points(:, :) = SPREAD(frame%positions(:, frame%center_atoms(a)), 2, na) + grid%rad(ir)*directions
               weights(:) = 0.5_dp*grid%wr(ir)*angular_weights
               DO ia = 1, na
                  CALL upf_radial_fields_evaluate(frame%delta_cache(ka), grid%rad(ir)*directions(:, ia), scratch, gradient)
                  bra(ia, :, :) = TRANSPOSE(gradient)
               END DO
               IF (PRESENT(response)) THEN
                  CALL upf_radial_fields_periodic(frame%delta_cache(kb), points, frame%positions(:, frame%center_atoms(b)), &
                                                  frame%cell, images(:, :ni), frame%reduced_k, value, gradient=ket, &
                                                  gradient_response=dket, points_response=motion, &
                                                  center_response=atom_response(:, frame%center_atoms(b)), &
                                                  cell_response=cell_response, reduced_k_response=reduced_k_response)
               ELSE
                  CALL upf_radial_fields_periodic(frame%delta_cache(kb), points, frame%positions(:, frame%center_atoms(b)), &
                                                  frame%cell, images(:, :ni), frame%reduced_k, value, gradient=ket)
               END IF
               DO axis = 1, 3
                  CALL upf_inverse_pair(bra(:, :, axis), ket(:, :, axis), weights, pair)
                  matrix(p:q, u:v) = matrix(p:q, u:v) + pair
                  IF (.NOT. PRESENT(response)) CYCLE
                  CALL upf_inverse_pair(bra(:, :, axis), dket(:, :, axis), weights, pair)
                  response(p:q, u:v) = response(p:q, u:v) + pair
               END DO
            END DO
            DEALLOCATE (value, ket, pair)
            IF (PRESENT(response)) DEALLOCATE (dket)
         END DO
         IF (PRESENT(response)) DEALLOCATE (motion)
         DEALLOCATE (bra, gradient, scratch, points, weights, directions, angular_weights)
      END DO
      matrix = 0.5_dp*(matrix + CONJG(TRANSPOSE(matrix)))
      IF (PRESENT(response)) response = 0.5_dp*(response + CONJG(TRANSPOSE(response)))
   END SUBROUTINE qs_upf_inverse_cross_kinetic

! **************************************************************************************************
!> \brief Transpose the home-centered defining integrals for the coupled RI representation.
!> \param frame Original Gaussian and projector fields.
!> \param images Physical ket images in the same order as the defining convolution.
!> \param coupling_covector Energy derivative of each beta-Delta image integral.
!> \param overlaps_covector Energy derivative of each beta-Gaussian image integral.
!> \param atom_geometry Owner-local atom derivative, including movement of the home quadrature.
!> \param cell_geometry Owner-local lattice derivative at fixed home offsets and atom positions.
! **************************************************************************************************
   SUBROUTINE centered_kernel_adjoint(frame, images, coupling_covector, overlaps_covector, atom_geometry, cell_geometry)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coupling_covector(:, :, :), &
                                                            overlaps_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), delta(:, :), delta_gradient(:, :, :), &
                                                            g_delta(:, :), overlap(:, :), overlap_gradient(:, :, :)
      INTEGER                                            :: atom, axis, center, first, home, image, ir, kind, last, &
                                                            max_ao, na, nproj, p, q, single_image(3, 1)
      REAL(dp)                                           :: response
      REAL(dp), ALLOCATABLE                              :: angular_weights(:), directions(:, :), points(:, :), &
                                                            radial_beta(:), weights(:)
      TYPE(grid_atom_type), POINTER                      :: grid

      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      max_ao = MAXVAL(frame%ao_last - frame%ao_first + 1)
      nproj = SIZE(frame%coefficients, 1)
      DO center = frame%point_comm%mepos + 1, SIZE(frame%center_atoms), frame%point_comm%num_pe
         home = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         grid => frame%defining_atom_grids(kind)%grid
         CPASSERT(ASSOCIATED(grid))
         CALL centered_grid(frame%defining_atom_grids(kind), directions, angular_weights)
         na = SIZE(angular_weights)
         ALLOCATE (points(3, na), weights(na), radial_beta(last - first + 1), beta(na, last - first + 1), &
                   delta(na, nproj), delta_gradient(na, nproj, 3), g_delta(na, nproj), &
                   overlap(last - first + 1, max_ao), overlap_gradient(last - first + 1, max_ao, 3))
         DO image = 1, SIZE(images, 2)
            single_image(:, 1) = images(:, image)
            DO atom = 1, SIZE(frame%bases)
               p = frame%ao_first(atom)
               q = frame%ao_last(atom)
               IF (ALL(overlaps_covector(first:last, p:q, image) == 0.0_dp)) CYCLE
               CALL upf_projector_gaussian_overlap(frame%bases(atom)%gto_basis_set, &
                                   frame%defining_atom_grids(kind)%projectors, frame%positions(:, home), frame%positions(:, atom), &
                                                   frame%cell, single_image, [0.0_dp, 0.0_dp, 0.0_dp], overlap(:, :q - p + 1), &
                                                   gradient=overlap_gradient(:, :q - p + 1, :))
               DO axis = 1, 3
                  response = REAL(SUM(CONJG(overlaps_covector(first:last, p:q, image))*overlap_gradient(:, :q - p + 1, axis)), dp)
                  IF (home /= atom) THEN
                     atom_geometry(axis, home) = atom_geometry(axis, home) - response
                     atom_geometry(axis, atom) = atom_geometry(axis, atom) + response
                  END IF
                  cell_geometry(axis, :) = cell_geometry(axis, :) + response*REAL(images(:, image), dp)
               END DO
            END DO
         END DO
         DO ir = 1, grid%nr
            IF (grid%rad(ir) >= frame%beta_cache(kind)%radius) CYCLE
            CALL centered_shell(frame, center, grid%rad(ir), directions, points, beta, radial_beta)
            weights(:) = grid%wr(ir)*angular_weights
            DO image = 1, SIZE(images, 2)
               IF (ALL(coupling_covector(first:last, :, image) == 0.0_dp)) CYCLE
               g_delta(:, :) = SPREAD(weights, 2, nproj)*MATMUL(beta, coupling_covector(first:last, :, image))
               CALL qs_upf_inverse_lattice_delta_fields(frame, points, images(:, image), delta, delta_gradient)
               DO atom = 1, SIZE(frame%center_atoms)
                  IF (atom == center .AND. ALL(images(:, image) == 0)) CYCLE
                  p = frame%projector_first(atom)
                  q = frame%projector_last(atom)
                  CALL field_geometry(g_delta(:, p:q), delta_gradient(:, p:q, :), frame%center_atoms(atom))
               END DO
            END DO
         END DO
         DEALLOCATE (directions, angular_weights, points, weights, radial_beta, beta, delta, delta_gradient, g_delta, &
                     overlap, overlap_gradient)
      END DO

   CONTAINS

! **************************************************************************************************
!> \brief Move the ket relative to the home projector, including its physical image translation.
!> \param covector ...
!> \param gradient ...
!> \param ket_atom ...
! **************************************************************************************************
      SUBROUTINE field_geometry(covector, gradient, ket_atom)
         COMPLEX(dp), INTENT(IN)                            :: covector(:, :), gradient(:, :, :)
         INTEGER, INTENT(IN)                                :: ket_atom

         INTEGER                                            :: axis
         REAL(dp)                                           :: contraction

         DO axis = 1, 3
            contraction = REAL(SUM(CONJG(covector)*gradient(:, :, axis)), dp)
            atom_geometry(axis, home) = atom_geometry(axis, home) + contraction
            atom_geometry(axis, ket_atom) = atom_geometry(axis, ket_atom) - contraction
            cell_geometry(axis, :) = cell_geometry(axis, :) - contraction*REAL(images(:, image), dp)
         END DO
      END SUBROUTINE field_geometry
   END SUBROUTINE centered_kernel_adjoint

! **************************************************************************************************
!> \brief Select the same angular weights for the defining integrals and their adjoints.
!> \param rule Native atom grid and optional rotated directions.
!> \param directions ...
!> \param weights ...
! **************************************************************************************************
   SUBROUTINE centered_grid(rule, directions, weights)
      TYPE(qs_upf_inverse_atom_grid_ref_type), INTENT(IN) :: rule
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: directions(:, :), weights(:)

      IF (ALLOCATED(rule%directions)) THEN
         ALLOCATE (directions, SOURCE=rule%directions)
         ALLOCATE (weights, SOURCE=rule%angular_weights)
      ELSE
         ASSOCIATE (grid => rule%grid)
            ALLOCATE (directions(3, grid%ng_sphere), weights(grid%ng_sphere))
            directions(1, :) = grid%sin_pol*grid%cos_azi
            directions(2, :) = grid%sin_pol*grid%sin_azi
            directions(3, :) = grid%cos_pol
            weights(:) = grid%wa
         END ASSOCIATE
      END IF
   END SUBROUTINE centered_grid

! **************************************************************************************************
!> \brief Evaluate one home-projector shell with fixed Cartesian offsets.
!> \param frame ...
!> \param center ...
!> \param radius ...
!> \param directions ...
!> \param points ...
!> \param beta ...
!> \param values Scratch for one point.
! **************************************************************************************************
   SUBROUTINE centered_shell(frame, center, radius, directions, points, beta, values)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center
      REAL(dp), INTENT(IN)                               :: radius, directions(:, :)
      REAL(dp), INTENT(OUT)                              :: points(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: beta(:, :)
      REAL(dp), INTENT(OUT)                              :: values(:)

      INTEGER                                            :: ia, kind

      kind = frame%center_kinds(center)
      points(:, :) = SPREAD(frame%positions(:, frame%center_atoms(center)), 2, SIZE(directions, 2)) + radius*directions
      DO ia = 1, SIZE(directions, 2)
         CALL upf_radial_fields_evaluate(frame%beta_cache(kind), radius*directions(:, ia), values)
         beta(ia, :) = values
      END DO
   END SUBROUTINE centered_shell

END MODULE qs_upf_inverse_lattice

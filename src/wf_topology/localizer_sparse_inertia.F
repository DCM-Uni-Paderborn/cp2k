!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Distributed sparse LDL inertia and reusable metric factors.
!> \author Thomas D. Kuehne, tkuehne@cp2k.org
! **************************************************************************************************
MODULE localizer_sparse_inertia
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE localizer_dbcsr_factor,          ONLY: localizer_analyze,&
                                              localizer_factor_release,&
                                              localizer_factor_solve,&
                                              localizer_factor_type,&
                                              localizer_factorize,&
                                              localizer_pattern_type
   USE message_passing,                 ONLY: mp_para_env_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: sparse_inertia_type, sparse_inertia_start, &
             sparse_inertia_count, sparse_inertia_finish
   PUBLIC :: sparse_metric_start, sparse_metric_solve

   TYPE sparse_inertia_type
      TYPE(localizer_factor_type) :: native
      TYPE(localizer_pattern_type) :: plan
      INTEGER, ALLOCATABLE :: rows(:), cols(:)
      LOGICAL :: retain = .FALSE.
      LOGICAL :: initialized = .FALSE.
      LOGICAL :: factor_valid = .FALSE.
      INTEGER :: order = 0, factorizations = 0
      INTEGER(KIND=int_8) :: factor_entries = 0, input_entries = 0, factor_workspace_entries = 0
      REAL(KIND=dp) :: peak_memory_mb = 0.0_dp
   END TYPE sparse_inertia_type

CONTAINS

! **************************************************************************************************
!> \brief Analyze one distributed, lower-triangular coordinate pattern. Duplicates are summed.
!> \param state Caller-owned factorization context
!> \param order Real matrix order
!> \param rows Local one-based row coordinates
!> \param cols Local one-based column coordinates
!> \param para_env Communicator for collective calls
!> \param status Zero on success; negative for invalid input
!> \param positive_definite Retain the factors for metric solves
! **************************************************************************************************
   SUBROUTINE sparse_inertia_start(state, order, rows, cols, para_env, status, positive_definite)
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: state
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: status
      LOGICAL, INTENT(IN), OPTIONAL                      :: positive_definite

      INTEGER                                            :: invalid, maximum(2), minimum(2)

      invalid = 0
      IF (state%initialized .OR. order < 1 .OR. SIZE(rows) /= SIZE(cols)) invalid = 1
      IF (ANY(rows < 1) .OR. ANY(rows > order) .OR. ANY(cols < 1)) invalid = 1
      IF (SIZE(rows) == SIZE(cols)) THEN
         IF (ANY(cols > rows)) invalid = 1
      END IF
      CALL para_env%max(invalid)
      status = -1
      IF (invalid /= 0) RETURN
      state%retain = .FALSE.
      IF (PRESENT(positive_definite)) state%retain = positive_definite
      minimum = [order, MERGE(1, 0, state%retain)]
      maximum = minimum
      CALL para_env%min(minimum)
      CALL para_env%max(maximum)
      IF (ANY(minimum /= maximum)) RETURN
      ALLOCATE (state%rows, SOURCE=rows)
      ALLOCATE (state%cols, SOURCE=cols)
      state%order = order
      state%initialized = .TRUE.
      state%factor_valid = .FALSE.
      state%factorizations = 0
      state%factor_entries = 0
      state%factor_workspace_entries = 0
      state%peak_memory_mb = 0.0_dp
      state%input_entries = INT(SIZE(rows), int_8)
      CALL para_env%sum(state%input_entries)
      status = 0
   END SUBROUTINE sparse_inertia_start

! **************************************************************************************************
!> \brief Numerically factor the same pattern, with no static pivot perturbation or compression.
!> \param state Analyzed factorization context
!> \param values Local lower-triangle values
!> \param para_env Communicator for collective calls
!> \param negative Number of negative eigenvalues of the real matrix
!> \param status 0 success, 1 singular or failed positivity test, -4 numerical failure
!> \param positive_only Only require a positive definiteness test, without retaining solve factors
! **************************************************************************************************
   SUBROUTINE sparse_inertia_count(state, values, para_env, negative, status, positive_only)
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: state
      REAL(KIND=dp), INTENT(IN)                          :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: negative, status
      LOGICAL, INTENT(IN), OPTIONAL                      :: positive_only

      INTEGER                                            :: invalid

      negative = 0
      state%factor_valid = .FALSE.
      invalid = 0
      IF (.NOT. state%initialized) invalid = 1
      IF (state%initialized) THEN
         IF (SIZE(values) /= SIZE(state%rows)) invalid = 1
      END IF
      IF (.NOT. ALL(ieee_is_finite(values))) invalid = 1
      CALL para_env%max(invalid)
      status = -4
      IF (invalid /= 0) RETURN
      IF (state%factorizations == 0) THEN
         CALL localizer_analyze(state%order, state%rows, state%cols, state%input_entries, para_env, state%plan)
      END IF
      CALL localizer_factorize(state%order, state%rows, state%cols, values, para_env, &
                               state%native, negative, status, state%retain, positive_only=positive_only, plan=state%plan)
      state%factorizations = state%factorizations + 1
      state%factor_entries = MAX(state%factor_entries, state%native%entries)
      state%factor_workspace_entries = MAX(state%factor_workspace_entries, state%native%workspace_entries)
      state%peak_memory_mb = MAX(state%peak_memory_mb, state%native%peak_memory_mb)
      state%factor_valid = status == 0
   END SUBROUTINE sparse_inertia_count

! **************************************************************************************************
!> \brief Validate a sparse SPD metric and retain its factors for repeated right hand sides.
!> \param state New factorization context
!> \param order Matrix dimension
!> \param rows Distributed lower COO rows
!> \param cols Distributed lower COO columns
!> \param values Additive metric entries
!> \param identity Identity on the same COO pattern
!> \param tolerance Lower condition-ratio threshold
!> \param para_env Communicator
!> \param ratio Conservative lower eigenvalue/row-norm ratio
!> \param status 0 success, -2 invalid metric, -4 solver failure
! **************************************************************************************************
   SUBROUTINE sparse_metric_start(state, order, rows, cols, values, identity, tolerance, para_env, ratio, status)
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: state
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:), identity(:), tolerance
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(OUT)                              :: ratio
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: i, info, invalid, negative
      REAL(dp)                                           :: lower, upper
      REAL(dp), ALLOCATABLE                              :: shifted(:), sums(:)

      ratio = 0.0_dp
      invalid = 0
      IF (SIZE(values) /= SIZE(rows) .OR. SIZE(identity) /= SIZE(rows)) invalid = 1
      IF (.NOT. ieee_is_finite(tolerance)) invalid = 1
      IF (tolerance <= 0.0_dp .OR. tolerance >= 1.0_dp) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(values)) .OR. .NOT. ALL(ieee_is_finite(identity))) invalid = 1
      CALL para_env%max(invalid)
      status = -2
      IF (invalid /= 0) RETURN
      CALL sparse_inertia_start(state, order, rows, cols, para_env, status, positive_definite=.TRUE.)
      IF (status /= 0) RETURN
      ALLOCATE (sums(order), shifted(SIZE(values)))
      sums = 0.0_dp
      DO i = 1, SIZE(values)
         sums(rows(i)) = sums(rows(i)) + ABS(values(i))
         IF (rows(i) /= cols(i)) sums(cols(i)) = sums(cols(i)) + ABS(values(i))
      END DO
      CALL para_env%sum(sums)
      upper = MAXVAL(sums)
      status = -2
      IF (.NOT. ieee_is_finite(upper) .OR. upper <= TINY(1.0_dp)) RETURN
      ! Only the final unshifted metric is reused for linear solves.
      state%retain = .FALSE.
      CALL sparse_inertia_count(state, values, para_env, negative, info, positive_only=.TRUE.)
      IF (info < 0) status = info
      IF (info /= 0 .OR. negative /= 0) RETURN
      lower = 0.5_dp*upper
      DO i = 1, 100
         lower = MAX(lower, tolerance*upper*(1.0_dp + 16.0_dp*EPSILON(lower)))
         shifted(:) = values - lower*identity
         CALL sparse_inertia_count(state, shifted, para_env, negative, info, positive_only=.TRUE.)
         IF (info < 0) THEN
            status = info
            RETURN
         END IF
         IF (info == 0 .AND. negative == 0) THEN
            ratio = lower/upper
            EXIT
         END IF
         IF (lower <= tolerance*upper*(1.0_dp + 16.0_dp*EPSILON(lower))) RETURN
         lower = lower*0.5_dp
      END DO
      IF (ratio <= tolerance) RETURN
      state%retain = .TRUE.
      CALL sparse_inertia_count(state, values, para_env, negative, status)
      IF (status == 0 .AND. negative /= 0) status = -2
   END SUBROUTINE sparse_metric_start

! **************************************************************************************************
!> \brief Collective repeated solves using retained metric factors, without refactorization.
!> \param state Successfully factored metric
!> \param rhs Replicated right hand sides, replaced by replicated solutions
!> \param para_env Communicator
!> \param status 0 success, -4 failure
! **************************************************************************************************
   SUBROUTINE sparse_metric_solve(state, rhs, para_env, status)
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: state
      REAL(dp), CONTIGUOUS, INTENT(INOUT)                :: rhs(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: invalid

      invalid = 0
      IF (.NOT. state%factor_valid .OR. .NOT. state%initialized) invalid = 1
      IF (SIZE(rhs, 1) /= state%order .OR. SIZE(rhs, 2) < 1) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(rhs))) invalid = 1
      CALL para_env%max(invalid)
      status = -4
      IF (invalid /= 0) RETURN
      IF (ALLOCATED(state%plan%permutation)) rhs(state%plan%permutation, :) = rhs
      CALL localizer_factor_solve(state%native, rhs, para_env, status)
      IF (ALLOCATED(state%plan%permutation)) rhs = rhs(state%plan%permutation, :)
   END SUBROUTINE sparse_metric_solve

! **************************************************************************************************
!> \brief Release factors and caller-owned coordinate buffers collectively.
!> \param state Factorization context, including a failed analysis
! **************************************************************************************************
   SUBROUTINE sparse_inertia_finish(state)
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: state

      IF (.NOT. state%initialized) RETURN
      CALL localizer_factor_release(state%native)
      state%plan = localizer_pattern_type()
      IF (ALLOCATED(state%rows)) DEALLOCATE (state%rows, state%cols)
      state%initialized = .FALSE.
      state%factor_valid = .FALSE.
   END SUBROUTINE sparse_inertia_finish

END MODULE localizer_sparse_inertia

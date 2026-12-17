!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Sparse class A index and metric-aware gap bounds from shifted inertia counts.
!> \author Thomas D. Kuehne, tkuehne@cp2k.org
! **************************************************************************************************
MODULE spectral_localizer_sparse
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE localizer_sparse_inertia,        ONLY: sparse_inertia_count,&
                                              sparse_inertia_finish,&
                                              sparse_inertia_start,&
                                              sparse_inertia_type,&
                                              sparse_metric_solve
   USE message_passing,                 ONLY: mp_para_env_type

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: localizer_sparse_evaluate

CONTAINS

! **************************************************************************************************
!> \brief Analyze a realified Hermitian pencil without dense storage or a metric inverse square root.
!> \param order Realified order (twice the complex localizer dimension)
!> \param rows Distributed lower COO row indices, including identity entries
!> \param cols Distributed lower COO column indices
!> \param a Local covariant localizer values
!> \param b Local metric values on the union pattern
!> \param identity Local identity values on the same pattern
!> \param para_env Communicator
!> \param metric_tol Minimum numerical lower bound on the overlap condition ratio
!> \param gap_tol Absolute gap threshold
!> \param invariant Resolved half-signature of the complex localizer
!> \param gap_lower Lower bound on the nearest absolute generalized eigenvalue
!> \param gap_upper Upper bound on that eigenvalue
!> \param metric_ratio Conservative lower bound on lambda_min(B)/lambda_max(B)
!> \param statistics Factorization counts, workspace and input size (context is closed on return)
!> \param status 0 resolved, 1 unresolved, -1 input, -2 metric, -4 solver, -5 unavailable
!> \param use_native Use native DBCSR LDL (default), otherwise MUMPS
! **************************************************************************************************
   SUBROUTINE localizer_sparse_evaluate(order, rows, cols, a, b, identity, para_env, metric_tol, gap_tol, &
                                        invariant, gap_lower, gap_upper, metric_ratio, statistics, status, use_native)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(KIND=dp), INTENT(IN)                          :: a(:), b(:), identity(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: metric_tol, gap_tol
      INTEGER, INTENT(OUT)                               :: invariant
      REAL(KIND=dp), INTENT(OUT)                         :: gap_lower, gap_upper, metric_ratio
      TYPE(sparse_inertia_type), INTENT(INOUT)           :: statistics
      INTEGER, INTENT(OUT)                               :: status
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_native

      INTEGER                                            :: i, info, invalid, iteration, classification, probe, &
                                                            metric_factorizations, metric_retries, &
                                                            negative, reference
      INTEGER(KIND=int_8)                                :: metric_entries, metric_workspace
      REAL(KIND=dp)                                      :: anorm, bnorm, metric_memory, metric_min, &
                                                            mid, resolution, threshold, trials(2)
      REAL(KIND=dp), ALLOCATABLE                         :: sums(:, :), values(:)

      LOGICAL, ALLOCATABLE                               :: in_metric(:)
      INTEGER, ALLOCATABLE                               :: br(:), bc(:), permutation(:)
      INTEGER                                            :: components, stride, r, c
      REAL(dp), ALLOCATABLE                              :: mass(:), unit(:)
      REAL(dp)                                           :: estimate

      invariant = 0
      gap_lower = 0.0_dp
      gap_upper = 0.0_dp
      metric_ratio = 0.0_dp
      metric_factorizations = 0
      metric_retries = 0
      metric_entries = 0
      metric_workspace = 0
      metric_memory = 0.0_dp
      invalid = 0
      IF (order < 4 .OR. MOD(order, 4) /= 0) invalid = 1
      IF (SIZE(rows) /= SIZE(cols) .OR. SIZE(rows) /= SIZE(a) .OR. &
          SIZE(rows) /= SIZE(b) .OR. SIZE(rows) /= SIZE(identity)) invalid = 1
      IF (ANY(rows < 1) .OR. ANY(rows > order) .OR. ANY(cols < 1)) invalid = 1
      IF (SIZE(cols) == SIZE(rows)) THEN
         IF (ANY(cols > rows)) invalid = 1
      END IF
      IF (.NOT. ALL(ieee_is_finite(a)) .OR. .NOT. ALL(ieee_is_finite(b))) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(identity))) invalid = 1
      IF (.NOT. ALL(ieee_is_finite([metric_tol, gap_tol]))) invalid = 1
      IF (metric_tol <= 0.0_dp .OR. metric_tol >= 1.0_dp .OR. gap_tol < 0.0_dp) invalid = 1
      CALL para_env%max(invalid)
      status = -1
      IF (invalid /= 0) RETURN
      ! Exclude the often much denser localizer-only coordinates from the metric analysis.
      in_metric = b /= 0.0_dp .OR. identity /= 0.0_dp
      br = PACK(rows, in_metric)
      bc = PACK(cols, in_metric)
      mass = PACK(b, in_metric)
      unit = PACK(identity, in_metric)
      DEALLOCATE (in_metric)
      CALL sparse_inertia_start(statistics, order, br, bc, para_env, status, &
                                positive_definite=.TRUE., use_native=use_native)
      IF (status /= 0) THEN
         CALL sparse_inertia_finish(statistics)
         RETURN
      END IF
      ALLOCATE (sums(order, 2), values(SIZE(a)))
      sums = 0.0_dp
      DO i = 1, SIZE(a)
         sums(rows(i), :) = sums(rows(i), :) + [ABS(a(i)), ABS(b(i))]
         IF (rows(i) /= cols(i)) sums(cols(i), :) = sums(cols(i), :) + [ABS(a(i)), ABS(b(i))]
      END DO
      CALL para_env%sum(sums)
      anorm = MAXVAL(sums(:, 1))
      bnorm = MAXVAL(sums(:, 2))
      status = -2
      IF (bnorm <= TINY(1.0_dp) .OR. .NOT. ieee_is_finite(bnorm)) GOTO 900
      statistics%retain = .FALSE.
      CALL sparse_inertia_count(statistics, mass, para_env, negative, info, positive_only=.TRUE.)
      IF (info < 0) status = -4
      IF (info /= 0 .OR. negative /= 0) GOTO 900
      metric_min = 0.0_dp
      mid = 0.5_dp*bnorm
      ! A conservative bound needs only one successful shifted SPD factorization, not an eigenvalue.
      ! MUMPS uses non-pivoted LDL for SYM=1, so success alone does NOT imply positive definiteness.
      DO iteration = 1, 100
         mid = MAX(mid, metric_tol*bnorm*(1.0_dp + 16.0_dp*EPSILON(1.0_dp)))
         values(:SIZE(mass)) = mass - mid*unit
         CALL sparse_inertia_count(statistics, values(:SIZE(mass)), para_env, negative, info, positive_only=.TRUE.)
         IF (info < 0) THEN
            status = -4
            GOTO 900
         END IF
         IF (info == 0 .AND. negative == 0) THEN
            metric_min = mid
            EXIT
         END IF
         IF (mid <= metric_tol*bnorm*(1.0_dp + 16.0_dp*EPSILON(1.0_dp))) EXIT
         mid = 0.5_dp*mid
      END DO
      metric_ratio = metric_min/bnorm
      IF (metric_ratio <= metric_tol) GOTO 900
      metric_factorizations = statistics%factorizations
      metric_retries = statistics%workspace_retries
      metric_entries = statistics%factor_entries
      metric_workspace = statistics%factor_workspace_entries
      metric_memory = statistics%peak_memory_mb
      CALL sparse_inertia_finish(statistics)
      ! The localizer and its energy shifts are indefinite and must retain numerical pivoting.
      CALL sparse_inertia_start(statistics, order, rows, cols, para_env, status, use_native=use_native)
      IF (status /= 0) GOTO 900
      status = -1
      IF (.NOT. ieee_is_finite(anorm)) GOTO 900
      ! Bring the real/imaginary and Clifford partners into the same diagonal
      ! tiles. Apply the same congruence to every shift and to the Ritz metric.
      ! The original COO ordering (in particular the Pfaffian orientation) is untouched.
      IF (statistics%native_backend .AND. statistics%input_entries >= INT(order, int_8)*order/32) THEN
         components = MERGE(8, 4, MOD(order, 8) == 0)
         stride = order/components
         ALLOCATE (permutation(order))
         DO i = 1, order
            permutation(i) = MOD(i - 1, stride)*components + (i - 1)/stride + 1
         END DO
         DO i = 1, SIZE(rows)
            r = permutation(rows(i))
            c = permutation(cols(i))
            statistics%rows(i) = MAX(r, c)
            statistics%cols(i) = MIN(r, c)
         END DO
         br(:) = permutation(br)
         bc(:) = permutation(bc)
      END IF
      statistics%retain = .TRUE.
      CALL sparse_inertia_count(statistics, a, para_env, reference, info)
      statistics%retain = .FALSE.
      status = -4
      IF (info < 0) GOTO 900
      status = 1
      IF (info /= 0 .OR. MOD(reference, 2) /= 0) GOTO 900
      gap_upper = anorm/metric_min
      threshold = MAX(gap_tol, 100.0_dp*EPSILON(1.0_dp)*REAL(order, dp)*gap_upper)
      resolution = MAX(1.e-12_dp, 0.01_dp*gap_tol, 32.0_dp*EPSILON(1.0_dp)*gap_upper)
      CALL inverse_ritz_gap(statistics, br, bc, mass, para_env, resolution, estimate, permutation)
      ! A missed eigenspace or a poor Ritz estimate must never change the answer.
      IF (estimate > resolution .AND. estimate < gap_upper) THEN
         trials = estimate + [-0.45_dp, 0.45_dp]*resolution
         DO probe = 1, 2
            CALL classify_shift(trials(probe), classification)
            IF (classification < 0) THEN
               status = -4
               GOTO 900
            END IF
            IF (classification == 0) gap_lower = MAX(gap_lower, trials(probe))
            IF (classification == 1) gap_upper = MIN(gap_upper, trials(probe))
            IF (classification /= probe - 1) EXIT
         END DO
      END IF
      DO iteration = 1, 100
         IF (gap_upper - gap_lower <= resolution) EXIT
         mid = 0.5_dp*(gap_lower + gap_upper)
         CALL classify_shift(mid, classification)
         IF (classification < 0) THEN
            status = -4
            GOTO 900
         END IF
         IF (classification == 2) THEN
            ! Singular midpoints have no known inertia. Refine only with resolved nearby shifts.
            resolution = MAX(resolution, threshold)
            trials = [0.5_dp*(gap_lower + mid), 0.5_dp*(mid + gap_upper)]
            DO probe = 1, 2
               CALL classify_shift(trials(probe), classification)
               IF (classification < 0) THEN
                  status = -4
                  GOTO 900
               END IF
               IF (classification == 0) gap_lower = MAX(gap_lower, trials(probe))
               IF (classification == 1) gap_upper = MIN(gap_upper, trials(probe))
            END DO
         ELSE IF (classification == 1) THEN
            gap_upper = mid
         ELSE
            gap_lower = mid
         END IF
         IF (gap_upper - gap_lower <= resolution) EXIT
      END DO
      IF (gap_upper - gap_lower > resolution .OR. gap_lower <= threshold) GOTO 900
      invariant = (order - 2*reference)/4
      status = 0
900   CONTINUE
      CALL sparse_inertia_finish(statistics)
      statistics%factorizations = statistics%factorizations + metric_factorizations
      statistics%workspace_retries = statistics%workspace_retries + metric_retries
      statistics%factor_entries = MAX(statistics%factor_entries, metric_entries)
      statistics%factor_workspace_entries = MAX(statistics%factor_workspace_entries, metric_workspace)
      statistics%peak_memory_mb = MAX(statistics%peak_memory_mb, metric_memory)

   CONTAINS

! **************************************************************************************************
!> \brief A resolved crossing on either side bounds the gap, but a singular shift does not.
!> \param shift Absolute generalized eigenvalue trial
!> \param classification 0 inside the gap, 1 beyond a crossing, 2 unresolved, -4 solver error
! **************************************************************************************************
      SUBROUTINE classify_shift(shift, classification)
         REAL(dp), INTENT(IN)                               :: shift
         INTEGER, INTENT(OUT)                               :: classification

         INTEGER                                            :: code, count, side
         LOGICAL                                            :: unresolved

         unresolved = .FALSE.
         classification = 0
         DO side = -1, 1, 2
            values(:) = a + REAL(side, dp)*shift*b
            CALL sparse_inertia_count(statistics, values, para_env, count, code)
            IF (code < 0) THEN
               classification = -4
               RETURN
            ELSE IF (code /= 0) THEN
               unresolved = .TRUE.
            ELSE IF (count /= reference) THEN
               classification = 1
               RETURN
            END IF
         END DO
         IF (unresolved) classification = 2
      END SUBROUTINE classify_shift
   END SUBROUTINE localizer_sparse_evaluate

! **************************************************************************************************
!> \brief Estimate the nearest pole of A - x B with B-orthogonal inverse iteration.
!> \param state Retained factors of the unshifted, indefinite localizer
!> \param rows Distributed lower triangle of B
!> \param cols Column indices of B
!> \param b Additive metric entries
!> \param para_env Matrix communicator
!> \param resolution Requested absolute width of the inertia bracket
!> \param estimate Candidate only, never used as a bound without shifted inertia tests
!> \param permutation Optional change of coordinates for the starting vector
! **************************************************************************************************
   SUBROUTINE inverse_ritz_gap(state, rows, cols, b, para_env, resolution, estimate, permutation)
      TYPE(sparse_inertia_type), INTENT(INOUT) :: state
      INTEGER, INTENT(IN) :: rows(:), cols(:)
      REAL(dp), INTENT(IN) :: b(:), resolution
      TYPE(mp_para_env_type), POINTER :: para_env
      REAL(dp), INTENT(OUT) :: estimate
      INTEGER, INTENT(IN), OPTIONAL :: permutation(:)

      INTEGER, PARAMETER :: max_steps = 32
      INTEGER :: i, j, k, n, pass, info
      REAL(dp) :: norm, coeff, theta, projected(max_steps, max_steps), vectors(max_steps, max_steps), &
                  eig(max_steps), work(3*max_steps)
      REAL(dp), ALLOCATABLE :: v(:, :), bv(:, :), z(:, :), bz(:)

      n = state%order
      estimate = 0.0_dp
      ALLOCATE (v(n, MIN(n, max_steps)), bv(n, MIN(n, max_steps)), z(n, 1), bz(n))
      DO i = 1, n
         z(i, 1) = SIN(REAL(i, dp)) + COS(SQRT(2.0_dp)*REAL(i, dp))
      END DO
      IF (PRESENT(permutation)) z(permutation, 1) = z(:, 1)
      projected = 0.0_dp
      DO j = 0, MIN(n, max_steps)
         bz = 0.0_dp
         DO i = 1, SIZE(b)
            bz(rows(i)) = bz(rows(i)) + b(i)*z(cols(i), 1)
            IF (rows(i) /= cols(i)) bz(cols(i)) = bz(cols(i)) + b(i)*z(rows(i), 1)
         END DO
         CALL para_env%sum(bz)
         norm = DOT_PRODUCT(bz, z(:, 1))
         CALL para_env%bcast(norm, para_env%source)
         IF (.NOT. ieee_is_finite(norm) .OR. norm < 0.0_dp) RETURN
         norm = SQRT(norm)
         IF (j > 0) THEN
            ! A^{-1} B is self-adjoint in B. Only the small projection is dense.
            IF (para_env%is_source()) THEN
               vectors(:j, :j) = projected(:j, :j)
               CALL dsyev('V', 'U', j, vectors, max_steps, eig, work, SIZE(work), info)
               IF (info == 0) THEN
                  k = MAXLOC(ABS(eig(:j)), DIM=1)
                  theta = ABS(eig(k))
                  IF (theta > TINY(theta)) THEN
                     IF (norm*ABS(vectors(j, k))/theta <= 0.1_dp*resolution*theta) estimate = 1.0_dp/theta
                  END IF
               END IF
            END IF
            CALL para_env%bcast(estimate, para_env%source)
            IF (estimate > 0.0_dp) RETURN
         END IF
         IF (j == MIN(n, max_steps) .OR. norm <= TINY(norm)) RETURN
         v(:, j + 1) = z(:, 1)/norm
         bv(:, j + 1) = bz/norm
         z(:, 1) = bv(:, j + 1)
         CALL sparse_metric_solve(state, z, para_env, info)
         IF (info /= 0) RETURN
         DO pass = 1, 2
            DO k = 1, j + 1
               coeff = DOT_PRODUCT(bv(:, k), z(:, 1))
               projected(k, j + 1) = projected(k, j + 1) + coeff
               z(:, 1) = z(:, 1) - coeff*v(:, k)
            END DO
         END DO
      END DO
   END SUBROUTINE inverse_ritz_gap

END MODULE spectral_localizer_sparse

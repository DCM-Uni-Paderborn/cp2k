!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Sparse Pfaffian evaluation using distributed DBCSR factors.
!> \author Thomas D. Kuehne, tkuehne@cp2k.org
! **************************************************************************************************
MODULE localizer_sparse_pfaffian
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE localizer_dbcsr_factor,          ONLY: localizer_lower_pfaffian
   USE message_passing,                 ONLY: mp_para_env_type

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: sparse_z2_evaluate

CONTAINS

! **************************************************************************************************
!> \brief Resolve Z2 after the distributed inertia path has verified a positive metric and gap.
!> \param order Realified pencil order, eight times the scalar AO dimension
!> \param rows Distributed lower realified COO rows
!> \param cols Distributed lower realified COO columns
!> \param a Localizer values
!> \param b Metric values on the same union pattern
!> \param para_env Communicator
!> \param tolerance Relative structure and factor residual tolerance
!> \param metric_ratio Conservative numerical metric condition lower bound
!> \param gap Positive lower gap bracket from the independent inertia calculation
!> \param invariant Z2 index (valid only on success)
!> \param residual Largest factor solve-probe relative residual
!> \param fill Stored scalar panel entries (not total memory consumption)
!> \param status 0 success, 1 unresolved, -1 input, -3 structure, -4 solver, -6 memory
!> \param max_memory_bytes Per-rank numerical factor and solve buffer limit, default 4 GiB
!> \param peak_memory_bytes Peak requested numerical buffer bytes (not whole-process memory)
! **************************************************************************************************
   SUBROUTINE sparse_z2_evaluate(order, rows, cols, a, b, para_env, tolerance, metric_ratio, gap, &
                                 invariant, residual, fill, status, max_memory_bytes, peak_memory_bytes)
      INTEGER, INTENT(IN)                                :: order
      INTEGER, CONTIGUOUS, INTENT(IN)                    :: rows(:), cols(:)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: a(:), b(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(IN)                               :: tolerance, metric_ratio, gap
      INTEGER, INTENT(OUT)                               :: invariant
      REAL(dp), INTENT(OUT)                              :: residual
      INTEGER(int_8), INTENT(OUT)                        :: fill
      INTEGER, INTENT(OUT)                               :: status
      INTEGER(int_8), INTENT(IN), OPTIONAL               :: max_memory_bytes
      INTEGER(int_8), INTENT(OUT), OPTIONAL              :: peak_memory_bytes

      INTEGER(int_8)                                     :: limit, peak

      limit = 4096_int_8*1024_int_8**2
      IF (PRESENT(max_memory_bytes)) limit = max_memory_bytes
      CALL native_z2_evaluate(order, rows, cols, a, b, para_env, tolerance, metric_ratio, gap, &
                              invariant, residual, fill, status, limit, peak)
      IF (PRESENT(peak_memory_bytes)) peak_memory_bytes = peak
   END SUBROUTINE sparse_z2_evaluate

! **************************************************************************************************
!> \brief Distributed AII transformation Q=(I-iC)/sqrt(2), followed by real skew LDL.
!> \param order Realified Hermitian pencil dimension
!> \param rows Distributed lower realified COO rows
!> \param cols Distributed lower realified COO columns
!> \param a Localizer entries
!> \param b Positive metric entries, verified independently by caller
!> \param para_env Communicator
!> \param tolerance Relative structure and solve tolerance
!> \param metric_ratio Lower metric eigenvalue divided by the original COO infinity-norm bound
!> \param gap Positive generalized gap lower bound
!> \param invariant Z2 relative to the fixed atomic reference orientation
!> \param residual Largest independent solve residual
!> \param fill Distributed factor scalar entries
!> \param status 0 success, 1 unresolved, -1 input, -3 AII structure, -6 memory limit
!> \param limit Per-rank numerical matrix/panel/work bytes, excluding COO and metadata
!> \param peak Peak accepted numerical buffer bytes
! **************************************************************************************************
   SUBROUTINE native_z2_evaluate(order, rows, cols, a, b, para_env, tolerance, metric_ratio, gap, &
                                 invariant, residual, fill, status, limit, peak)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: a(:), b(:), tolerance, metric_ratio, &
                                                            gap
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: invariant, status
      REAL(dp), INTENT(OUT)                              :: residual
      INTEGER(int_8), INTENT(OUT)                        :: fill, peak
      INTEGER(int_8), INTENT(IN)                         :: limit
      INTEGER                                            :: dimensions(2), i, invalid, k, n, pf, &
                                                            quarter
      INTEGER(int_8)                                     :: limits(2), current_peak
      INTEGER, ALLOCATABLE                               :: tr_rows(:), tr_cols(:)
      REAL(dp)                                           :: a_scale, b_scale, error_a, error_b, &
                                                            metric_min, norm_a, norm_b, &
                                                            ranges(4, 2), symmetric_error, skew_norm
      REAL(dp), ALLOCATABLE                              :: real_a(:), bnorm(:)

      invariant = 0
      residual = 0.0_dp
      fill = 0
      peak = 0
      status = -1
      invalid = 0
      IF (order < 8 .OR. MOD(order, 8) /= 0 .OR. limit <= 0) invalid = 1
      IF (SIZE(rows) /= SIZE(cols) .OR. SIZE(rows) /= SIZE(a) .OR. SIZE(rows) /= SIZE(b)) invalid = 1
      IF (SIZE(a) > HUGE(0)/16) invalid = 1
      IF (ANY(rows < 1) .OR. ANY(rows > order) .OR. ANY(cols < 1)) invalid = 1
      IF (SIZE(rows) == SIZE(cols)) THEN
         IF (ANY(cols > rows)) invalid = 1
      END IF
      IF (.NOT. ALL(ieee_is_finite(a)) .OR. .NOT. ALL(ieee_is_finite(b))) invalid = 1
      IF (.NOT. ALL(ieee_is_finite([tolerance, metric_ratio, gap]))) invalid = 1
      IF (tolerance <= 0.0_dp .OR. tolerance >= 1.0_dp .OR. &
          metric_ratio <= 0.0_dp .OR. metric_ratio > 1.0_dp .OR. gap <= 0.0_dp) invalid = 1
      CALL para_env%max(invalid)
      IF (invalid /= 0) RETURN
      dimensions = order
      limits = limit
      ranges(:, 1) = [tolerance, metric_ratio, gap, REAL(order, dp)]
      ranges(:, 2) = ranges(:, 1)
      CALL para_env%min(dimensions(1))
      CALL para_env%max(dimensions(2))
      CALL para_env%min(limits(1))
      CALL para_env%max(limits(2))
      CALL para_env%min(ranges(:, 1))
      CALL para_env%max(ranges(:, 2))
      IF (dimensions(1) /= dimensions(2) .OR. limits(1) /= limits(2) .OR. ANY(ranges(:, 1) /= ranges(:, 2))) RETURN
      status = -6
      IF (INT(order, int_8) > limit/8_int_8) RETURN
      a_scale = 0.0_dp
      b_scale = 0.0_dp
      IF (SIZE(a) > 0) THEN
         a_scale = MAXVAL(ABS(a))
         b_scale = MAXVAL(ABS(b))
      END IF
      CALL para_env%max(a_scale)
      CALL para_env%max(b_scale)
      status = 1
      IF (a_scale <= TINY(1.0_dp) .OR. b_scale <= TINY(1.0_dp)) RETURN
      n = order/2
      quarter = n/4
      ALLOCATE (bnorm(order))
      bnorm = 0.0_dp
      DO i = 1, SIZE(b)
         bnorm(rows(i)) = bnorm(rows(i)) + ABS(b(i)/b_scale)
         IF (rows(i) /= cols(i)) bnorm(cols(i)) = bnorm(cols(i)) + ABS(b(i)/b_scale)
      END DO
      CALL para_env%sum(bnorm)
      metric_min = metric_ratio*MAXVAL(bnorm)
      DEALLOCATE (bnorm)
      peak = 8_int_8*order
      CALL assemble_lower()
      IF (status /= 0) RETURN
      error_a = error_a + symmetric_error
      status = -3
      IF (error_a > tolerance*norm_a .OR. error_b > tolerance*norm_b) RETURN
      status = 1
      IF (error_a > 0.0_dp) THEN
         ! Compare physical units logarithmically without overflow from disparate L/B scales.
         IF (LOG(error_a) + LOG(a_scale) >= LOG(0.25_dp) + LOG(gap) + LOG(metric_min) + LOG(b_scale)) RETURN
      END IF
      status = -1
      IF (symmetric_error > tolerance*skew_norm) RETURN
      status = 1
      IF (skew_norm <= TINY(1.0_dp)) RETURN
      current_peak = 0
      CALL localizer_lower_pfaffian(n, tr_rows(:k), tr_cols(:k), real_a(:k), para_env, tolerance, pf, residual, &
                                    fill, status, limit, current_peak)
      peak = MAX(peak, current_peak)
      IF (status == 0) invariant = (1 - (-1)**quarter*pf)/2

   CONTAINS

! **************************************************************************************************
!> \brief Route each unordered pair of charge-conjugate doublets to one rank before transforming.
!> \param index Received original COO indices
!> \param value Received normalized localizer and metric
!> \param count Number of received entries, excluding MPI padding
! **************************************************************************************************
      SUBROUTINE distribute_doublets(index, value, count)
         INTEGER, ALLOCATABLE, INTENT(OUT)                  :: index(:, :)
         REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: value(:, :)
         INTEGER, INTENT(OUT)                               :: count

         INTEGER                                            :: dest, j, np, pass, slot
         INTEGER, ALLOCATABLE                               :: position(:), recv_count(:), &
                                                               recv_disp(:), send_count(:), &
                                                               send_disp(:), send_index(:, :)
         REAL(dp), ALLOCATABLE                              :: send_value(:, :)

         np = para_env%num_pe
         ALLOCATE (send_count(0:np - 1), recv_count(0:np - 1), send_disp(0:np - 1), &
                   recv_disp(0:np - 1), position(0:np - 1))
         send_count = 0
         send_disp = 0
         status = -6
         DO pass = 1, 2
            position(:) = send_disp
            DO j = 1, SIZE(a)
               ! The lower right realification block duplicates the real part.
               IF (cols(j) > n .OR. (a(j) == 0.0_dp .AND. b(j) == 0.0_dp)) CYCLE
               dest = MOD(MAX(group_id(rows(j)), group_id(cols(j))) - 1, np)
               IF (pass == 1) THEN
                  send_count(dest) = send_count(dest) + 1
               ELSE
                  position(dest) = position(dest) + 1
                  slot = position(dest)
                  send_index(:, slot) = [rows(j), cols(j)]
                  send_value(:, slot) = [a(j)/a_scale, b(j)/b_scale]
               END IF
            END DO
            IF (pass == 1) THEN
               CALL para_env%alltoall(send_count, recv_count, 1)
               invalid = MERGE(1, 0, SUM(INT(recv_count, int_8)) > HUGE(0)/8)
               CALL para_env%max(invalid)
               IF (invalid /= 0) RETURN
               count = SUM(recv_count)
               recv_disp(0) = 0
               DO j = 1, np - 1
                  send_disp(j) = send_disp(j - 1) + send_count(j - 1)
                  recv_disp(j) = recv_disp(j - 1) + recv_count(j - 1)
               END DO
               ALLOCATE (send_index(2, MAX(1, SUM(send_count))), send_value(2, MAX(1, SUM(send_count))), &
                         INDEX(2, MAX(1, count)), value(2, MAX(1, count)))
            END IF
         END DO
         CALL para_env%alltoall(send_index, 2*send_count, 2*send_disp, index, 2*recv_count, 2*recv_disp)
         CALL para_env%alltoall(send_value, 2*send_count, 2*send_disp, value, 2*recv_count, 2*recv_disp)
         status = 0
      END SUBROUTINE distribute_doublets

! **************************************************************************************************
!> \brief Representative of a pair under the signed block reversal C, ignoring realification.
!> \param idx Original coordinate
!> \return Pair representative in 1:n/2
! **************************************************************************************************
      PURE INTEGER FUNCTION group_id(idx)
         INTEGER, INTENT(IN)                                :: idx

         INTEGER                                            :: block

         block = MOD((idx - 1)/quarter, 4)
         group_id = MIN(block, 3 - block)*quarter + MOD(idx - 1, quarter) + 1
      END FUNCTION group_id

! **************************************************************************************************
!> \brief Sum duplicates and measure all structure defects on one pair of doublets at a time.
! **************************************************************************************************
      SUBROUTINE assemble_lower()
         COMPLEX(dp)                                        :: block(2, 4, 4), v(2)
         INTEGER                                            :: col, coord(4), count, dim, g, h, hi, &
                                                               j, l, lo, m, next, ntouched, r, &
                                                               row, s
         INTEGER(int_8)                                     :: capacity
         INTEGER, ALLOCATABLE                               :: first(:), INDEX(:, :), link(:), &
                                                               second(:), touched(:)
         REAL(dp)                                           :: skew, weights(4)
         REAL(dp), ALLOCATABLE                              :: norms(:, :), value(:, :)

         status = -6
         IF (10_int_8*n + 64 > limit/8_int_8) RETURN
         CALL distribute_doublets(index, value, count)
         IF (status /= 0) RETURN
         peak = MAX(peak, 8_int_8*(10_int_8*n + 64))
         ALLOCATE (first(n/2), second(n/2), touched(n/2), link(count), norms(n, 10))
         first = 0
         second = 0
         norms = 0.0_dp
         ! Two bucket passes group entries by (hi,lo) in arrival order, with linear storage.
         capacity = 0
         DO j = 1, count
            hi = MAX(group_id(INDEX(1, j)), group_id(INDEX(2, j)))
            IF (first(hi) == 0) capacity = capacity + hi
            link(j) = first(hi)
            first(hi) = j
         END DO
         m = 4*INT(MIN(capacity, INT(count, int_8)))
         ALLOCATE (tr_rows(m), tr_cols(m), real_a(m))
         k = 0
         DO hi = 1, n/2
            j = first(hi)
            ntouched = 0
            DO WHILE (j /= 0)
               lo = MIN(group_id(INDEX(1, j)), group_id(INDEX(2, j)))
               IF (second(lo) == 0) THEN
                  ntouched = ntouched + 1
                  touched(ntouched) = lo
               END IF
               next = link(j)
               link(j) = second(lo)
               second(lo) = j
               j = next
            END DO
            DO l = 1, ntouched
               lo = touched(l)
               dim = MERGE(2, 4, lo == hi)
               coord = [lo, lo + MERGE(3, 1, lo <= quarter)*quarter, &
                        hi, hi + MERGE(3, 1, hi <= quarter)*quarter]
               block = 0.0_dp
               j = second(lo)
               second(lo) = 0
               DO WHILE (j /= 0)
                  row = MOD(INDEX(1, j) - 1, n) + 1
                  col = INDEX(2, j)
                  g = group_id(row)
                  h = group_id(col)
                  r = MERGE(1, 3, g == lo) + MERGE(0, 1, row == g)
                  s = MERGE(1, 3, h == lo) + MERGE(0, 1, col == h)
                  v = [CMPLX(0.0_dp, 0.5_dp*value(1, j), dp), CMPLX(0.5_dp*value(2, j), 0.0_dp, dp)]
                  IF (INDEX(1, j) > n) THEN
                     v = CMPLX(0.0_dp, 1.0_dp, dp)*v
                  ELSE IF (row /= col) THEN
                     CALL transform_entry(block, s, r, h, g, v)
                  END IF
                  CALL transform_entry(block, r, s, g, h, v)
                  j = link(j)
               END DO

               ! Both orientations are local. Only the strict lower skew part enters the factor.
               DO s = 1, dim
                  col = coord(s)
                  DO r = 1, dim
                     IF (dim == 4 .AND. (s <= 2 .EQV. r <= 2)) CYCLE
                     row = coord(r)
                     weights = ABS([REAL(block(1, r, s), dp), AIMAG(block(1, r, s)), &
                                    REAL(block(2, r, s), dp), AIMAG(block(2, r, s))])
                     norms(row, 1:4) = norms(row, 1:4) + weights
                     norms(col, 5:8) = norms(col, 5:8) + weights
                     norms(row, 9) = norms(row, 9) + ABS(0.5_dp*REAL(block(1, r, s) + block(1, s, r), dp))
                     skew = 0.5_dp*REAL(block(1, r, s) - block(1, s, r), dp)
                     norms(row, 10) = norms(row, 10) + ABS(skew)
                     IF (row <= col .OR. skew == 0.0_dp) CYCLE
                     k = k + 1
                     tr_rows(k) = row
                     tr_cols(k) = col
                     real_a(k) = skew
                  END DO
               END DO
            END DO
         END DO
         CALL para_env%sum(norms)
         status = -1
         IF (.NOT. ALL(ieee_is_finite(norms))) RETURN
         norm_a = MAXVAL(norms(:, 1:5:4))
         error_a = MAXVAL(norms(:, 2:6:4))
         norm_b = MAXVAL(norms(:, 3:7:4))
         error_b = MAXVAL(norms(:, 4:8:4))
         symmetric_error = MAXVAL(norms(:, 9))
         skew_norm = MAXVAL(norms(:, 10))
         status = 0
      END SUBROUTINE assemble_lower

! **************************************************************************************************
!> \brief Accumulate one contribution to i Q^H L Q and Q^H B Q in the doublet basis.
!> \param block Local matrix pair in interleaved doublet order
!> \param r Local row
!> \param s Local column
!> \param g Row representative
!> \param h Column representative
!> \param v Normalized entries including i/2 and 1/2, respectively
! **************************************************************************************************
      PURE SUBROUTINE transform_entry(block, r, s, g, h, v)
         COMPLEX(dp), INTENT(INOUT)                         :: block(2, 4, 4)
         INTEGER, INTENT(IN)                                :: r, s, g, h
         COMPLEX(dp), INTENT(IN)                            :: v(2)

         INTEGER                                            :: pr, ps
         REAL(dp)                                           :: sc, sr

         pr = IEOR(r - 1, 1) + 1
         ps = IEOR(s - 1, 1) + 1
         sr = MERGE(1.0_dp, -1.0_dp, g <= quarter)
         sc = MERGE(1.0_dp, -1.0_dp, h <= quarter)
         block(:, r, s) = block(:, r, s) + v
         block(:, pr, ps) = block(:, pr, ps) + (sr*sc)*v
         block(:, pr, s) = block(:, pr, s) + CMPLX(0.0_dp, sr, dp)*v
         block(:, r, ps) = block(:, r, ps) - CMPLX(0.0_dp, sc, dp)*v
      END SUBROUTINE transform_entry
   END SUBROUTINE native_z2_evaluate

END MODULE localizer_sparse_pfaffian

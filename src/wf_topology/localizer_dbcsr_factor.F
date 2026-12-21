!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Distributed pivoted LDL factors without sparse-direct-solver dependencies.
!> \author Thomas D. Kuehne, tkuehne@cp2k.org
! **************************************************************************************************
MODULE localizer_dbcsr_factor
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_new, dbcsr_distribution_release, dbcsr_distribution_type, &
        dbcsr_finalize, dbcsr_get_block_p, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_put_block, &
        dbcsr_release, dbcsr_type, dbcsr_type_no_symmetry, dbcsr_work_create
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_para_env_type
   USE util,                            ONLY: sort

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: localizer_factor_type, localizer_factorize, localizer_factor_solve, &
             localizer_factor_release
   PUBLIC :: localizer_analyze, localizer_pattern_type
   PUBLIC :: localizer_skew_coo, localizer_dbcsr_pfaffian, localizer_lower_pfaffian

   INTEGER, PARAMETER :: tile_size = 16, ldl_tile = 128, max_pivot_tiles = 3

   TYPE symbolic_front_type
      INTEGER, ALLOCATABLE :: rows(:)
   END TYPE symbolic_front_type

   TYPE localizer_pattern_type
      INTEGER :: tile = 0
      INTEGER, ALLOCATABLE :: permutation(:)
      TYPE(symbolic_front_type), ALLOCATABLE :: front(:)
   END TYPE localizer_pattern_type

   TYPE factor_panel_type
      INTEGER :: pivot(2) = 0, width = 0
      REAL(dp) :: inverse(2, 2) = 0.0_dp
      INTEGER, ALLOCATABLE :: rows(:), ipiv(:)
      REAL(dp), ALLOCATABLE :: values(:, :), diagonal(:, :)
   END TYPE factor_panel_type

   TYPE localizer_factor_type
      INTEGER :: tile = ldl_tile
      TYPE(factor_panel_type), ALLOCATABLE :: panels(:)
      INTEGER :: order = 0, steps = 0
      ! Real-buffer estimate excludes COO routing buffers and DBCSR metadata.
      REAL(dp) :: scale = 0.0_dp, peak_memory_mb = 0.0_dp
      INTEGER(int_8) :: entries = 0, workspace_entries = 0
      INTEGER(int_8) :: peak_memory_bytes = 0, retained_entries = 0, memory_limit = HUGE(0_int_8)
      LOGICAL :: valid = .FALSE.
   END TYPE localizer_factor_type

CONTAINS

! **************************************************************************************************
!> \brief Simulate block elimination once for the union of all shifted COO patterns.
!>        Compare natural and minimum-degree orders. The cost combines frontal updates,
!>        panel traffic and a fixed per-pivot cost expressed in small tile operations.
!> \param n Real matrix order
!> \param rows Distributed lower triangle, permuted in place
!> \param cols Distributed lower triangle, permuted in place
!> \param entries Global COO count
!> \param para_env Matrix communicator
!> \param plan Reusable symbolic columns and original-to-factor permutation
! **************************************************************************************************
   SUBROUTINE localizer_analyze(n, rows, cols, entries, para_env, plan)
      INTEGER, INTENT(IN)                                :: n
      INTEGER, INTENT(INOUT)                             :: rows(:), cols(:)
      INTEGER(int_8), INTENT(IN)                         :: entries
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(localizer_pattern_type), INTENT(OUT)          :: plan

      INTEGER                                            :: bs, col, i, j, k, mode, nb, p, row, width
      INTEGER, ALLOCATABLE                               :: adjacency(:, :), degree(:), graph(:, :), &
                                                            INDEX(:), SEQUENCE(:)
      LOGICAL, ALLOCATABLE                               :: live(:)
      REAL(dp)                                           :: best, cost, front

      IF (n < 2*ldl_tile .OR. entries >= INT(n, int_8)*n/32) RETURN
      best = HUGE(1.0_dp)
      bs = tile_size
      DO WHILE (bs <= ldl_tile)
         nb = (n - 1)/bs + 1
         ! Do not replicate a tile graph larger than the sparse input or MPI count.
         IF (INT(nb, int_8)*nb <= MIN(entries, INT(HUGE(nb), int_8))) THEN
            ALLOCATE (adjacency(nb, nb), graph(nb, nb), degree(nb), SEQUENCE(nb), live(nb), INDEX(nb))
            adjacency = 0
            DO i = 1, SIZE(rows)
               row = (rows(i) - 1)/bs + 1
               col = (cols(i) - 1)/bs + 1
               IF (row == col) CYCLE
               adjacency(row, col) = 1
            END DO
            CALL para_env%sum(adjacency)
            index(:) = [(i, i=1, nb)]
            DO mode = 1, 2
               graph(:, :) = MERGE(1, 0, adjacency /= 0 .OR. TRANSPOSE(adjacency) /= 0)
               degree(:) = SUM(graph, DIM=1)
               live = .TRUE.
               cost = 0.0_dp
               DO k = 1, nb
                  p = k
                  IF (mode == 2 .AND. k < nb) THEN
                     ! The ragged tile must stay last to preserve the element strides.
                     p = MINLOC(degree(:n/bs), DIM=1, MASK=live(:n/bs))
                  ELSE IF (mode == 2) THEN
                     p = FINDLOC(live, .TRUE., DIM=1)
                  END IF
                  SEQUENCE(k) = p
                  live(p) = .FALSE.
                  width = MIN(bs, n - (p - 1)*bs)
                  front = REAL(degree(p), dp)*bs
                  cost = cost + width*(front + width)**2 + 2*tile_size*width*(front + width) + (9*tile_size)**3
                  IF (cost >= best) EXIT
                  ! Newly adjacent live neighbours are the structural Schur fill.
                  DO j = 1, nb
                     IF (.NOT. live(j) .OR. graph(j, p) == 0) CYCLE
                     degree(j) = degree(j) - 1
                     DO i = j + 1, nb
                        IF (.NOT. live(i) .OR. graph(i, p) == 0 .OR. graph(i, j) /= 0) CYCLE
                        graph(i, j) = 1
                        graph(j, i) = 1
                        degree(i) = degree(i) + 1
                        degree(j) = degree(j) + 1
                     END DO
                  END DO
               END DO
               IF (cost >= best) CYCLE
               best = cost
               plan%tile = bs
               IF (ALLOCATED(plan%front)) DEALLOCATE (plan%front, plan%permutation)
               ALLOCATE (plan%front(nb), plan%permutation(n))
               DO k = 1, nb
                  p = SEQUENCE(k)
                  width = MIN(bs, n - (p - 1)*bs)
                  DO j = 1, width
                     plan%permutation((p - 1)*bs + j) = (k - 1)*bs + j
                  END DO
                  ALLOCATE (plan%front(k)%rows(COUNT(graph(SEQUENCE(k:), p) /= 0 .OR. INDEX(k:) == k)))
                  plan%front(k)%rows(:) = PACK(INDEX(k:), graph(SEQUENCE(k:), p) /= 0 .OR. INDEX(k:) == k)
               END DO
            END DO
            DEALLOCATE (adjacency, graph, degree, SEQUENCE, live, index)
         END IF
         bs = 2*bs
      END DO
      IF (.NOT. ALLOCATED(plan%front)) RETURN
      DO i = 1, SIZE(rows)
         row = plan%permutation(rows(i))
         col = plan%permutation(cols(i))
         rows(i) = MAX(row, col)
         cols(i) = MIN(row, col)
      END DO
   END SUBROUTINE localizer_analyze

! **************************************************************************************************
!> \brief Blocked LDL with complete and rook pivots on a distributed full-storage DBCSR Schur complement.
!> \param order Matrix dimension
!> \param rows Distributed lower-triangle coordinates, with additive duplicates
!> \param cols Distributed lower-triangle coordinates
!> \param values Matrix entries
!> \param para_env Matrix communicator
!> \param factor Factors retained only when requested
!> \param negative Negative inertia count
!> \param status 0 success, 1 numerically singular, -1 invalid input, -4 numerical failure
!> \param retain Retain distributed elimination panels for repeated solves
!> \param skew Factor a real skew-symmetric matrix with oriented 2x2 pivots
!> \param tolerance Relative numerical pivot threshold
!> \param pf_sign Pfaffian sign for skew input, zero if unresolved
!> \param max_memory_bytes Per-rank numerical matrix/panel/work buffer limit, excluding COO and metadata
!> \param positive_only Allow early rejection of a nonpositive metric without counting every pivot
!> \param plan Optional symbolic analysis for this permuted pattern
!> \note No fill is dropped and no pivot is perturbed. Replicated work is bounded by the panel width.
! **************************************************************************************************
   SUBROUTINE localizer_factorize(order, rows, cols, values, para_env, factor, negative, status, retain, &
                                  skew, tolerance, pf_sign, max_memory_bytes, positive_only, plan)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(localizer_factor_type), INTENT(INOUT)         :: factor
      INTEGER, INTENT(OUT)                               :: negative, status
      LOGICAL, INTENT(IN)                                :: retain
      LOGICAL, INTENT(IN), OPTIONAL                      :: skew
      REAL(dp), INTENT(IN), OPTIONAL                     :: tolerance
      INTEGER, INTENT(OUT), OPTIONAL                     :: pf_sign
      INTEGER(int_8), INTENT(IN), OPTIONAL               :: max_memory_bytes
      LOGICAL, INTENT(IN), OPTIONAL                      :: positive_only
      TYPE(localizer_pattern_type), INTENT(IN), OPTIONAL :: plan

      INTEGER, PARAMETER                                 :: panel_width = 64

      INTEGER                                            :: capacity, col, i, invalid, j, k, &
                                                            maximum(4), minimum(4), nrows, p(2), &
                                                            parity, pending, remaining, row, &
                                                            sign_accum, step, width
      INTEGER(int_8)                                     :: candidate(2), key, limit_range(2), &
                                                            new_entries, panel_entries, reserved, &
                                                            stored
      LOGICAL                                            :: check_spd, planned, skew_mode
      LOGICAL, ALLOCATABLE                               :: active(:)
      REAL(dp) :: alpha, bound, d(2, 2), determinant, eigenvalues(2), inverse(2, 2), &
         local_maxima(2), maxima(2), scale, threshold_range(2)
      REAL(dp), ALLOCATABLE                              :: columns(:, :), left(:, :), &
                                                            multipliers(:, :), right(:, :)
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(dbcsr_iterator_type)                          :: iterator
      TYPE(dbcsr_type)                                   :: matrix

      CALL localizer_factor_release(factor)
      IF (PRESENT(max_memory_bytes)) factor%memory_limit = max_memory_bytes
      negative = 0
      IF (PRESENT(pf_sign)) pf_sign = 0
      status = -1
      check_spd = .FALSE.
      IF (PRESENT(positive_only)) check_spd = positive_only
      skew_mode = .FALSE.
      IF (PRESENT(skew)) skew_mode = skew
      bound = 32.0_dp*EPSILON(1.0_dp)*REAL(order, dp)
      IF (PRESENT(tolerance)) bound = MAX(bound, tolerance)
      invalid = 0
      IF (order < 1 .OR. SIZE(rows) /= SIZE(cols) .OR. SIZE(rows) /= SIZE(values)) invalid = 1
      IF (skew_mode .AND. MOD(order, 2) /= 0) invalid = 1
      IF (PRESENT(tolerance)) THEN
         IF (.NOT. ieee_is_finite(tolerance)) invalid = 1
         IF (tolerance <= 0.0_dp .OR. tolerance >= 1.0_dp) invalid = 1
      END IF
      IF (ANY(rows < 1) .OR. ANY(rows > order) .OR. ANY(cols < 1)) invalid = 1
      IF (SIZE(rows) == SIZE(cols)) THEN
         IF (ANY(cols > rows)) invalid = 1
      END IF
      IF (.NOT. ALL(ieee_is_finite(values))) invalid = 1
      IF (factor%memory_limit <= 0) invalid = 1
      CALL para_env%max(invalid)
      IF (invalid /= 0) RETURN
      minimum = [order, MERGE(1, 0, retain), MERGE(1, 0, skew_mode), MERGE(1, 0, check_spd)]
      maximum = minimum
      CALL para_env%min(minimum)
      CALL para_env%max(maximum)
      IF (ANY(minimum /= maximum)) RETURN
      threshold_range = bound
      CALL para_env%min(threshold_range(1))
      CALL para_env%max(threshold_range(2))
      IF (threshold_range(1) /= threshold_range(2)) RETURN
      limit_range = factor%memory_limit
      CALL para_env%min(limit_range(1))
      CALL para_env%max(limit_range(2))
      IF (limit_range(1) /= limit_range(2)) RETURN
      scale = 0.0_dp
      IF (SIZE(values) > 0) scale = MAXVAL(ABS(values))
      CALL para_env%max(scale)
      status = 1
      IF (scale <= TINY(1.0_dp)) RETURN
      factor%order = order
      factor%scale = scale
      ! Use larger diagonal pivots only for populated symmetric pencils. A rejected
      ! panel restarts from the original COO with unrestricted inter-tile pivoting.
      IF (.NOT. skew_mode .AND. order >= 2*ldl_tile) THEN
         planned = .FALSE.
         IF (PRESENT(plan)) planned = ALLOCATED(plan%front)
         IF (.NOT. planned) THEN
            new_entries = COUNT(values /= 0.0_dp, KIND=int_8)
            CALL para_env%sum(new_entries)
            planned = new_entries >= INT(order, int_8)*order/32
         END IF
         IF (planned) THEN
            CALL distributed_block_ldl(rows, cols, values, para_env, factor, negative, status, retain, check_spd, bound, plan)
            IF (status == 0 .OR. status == 1) RETURN
            IF (ALLOCATED(factor%panels)) DEALLOCATE (factor%panels)
            factor%entries = 0
            factor%retained_entries = 0
            factor%steps = 0
            negative = 0
         END IF
      END IF
      reserved = 4_int_8*order + tile_size**2
      IF (retain) reserved = reserved + 4_int_8*order
      CALL import_matrix(order, rows, cols, values/scale, para_env, matrix, skew_mode, &
                         factor%memory_limit, reserved, stored, status)
      IF (status /= 0) THEN
         CALL dbcsr_release(matrix)
         RETURN
      END IF
      ! Narrow or genuinely sparse fronts do not amortize a replicated panel.
      new_entries = stored
      CALL para_env%sum(new_entries)
      capacity = 0
      IF (order >= panel_width .AND. new_entries >= INT(order, int_8)*order/8) THEN
         capacity = panel_width
         IF (stored + reserved + 2_int_8*order*capacity > factor%memory_limit/8_int_8) capacity = 0
         CALL para_env%min(capacity)
      END IF
      reserved = reserved + 2_int_8*order*capacity
      ALLOCATE (left(order, capacity), right(order, capacity))
      pending = 0
      CALL reserve_buffers(stored + reserved, factor, para_env, status)
      IF (status /= 0) THEN
         CALL dbcsr_release(matrix)
         RETURN
      END IF
      ALLOCATE (active(order), columns(order, 2), multipliers(order, 2))
      IF (retain) ALLOCATE (factor%panels(order))
      active = .TRUE.
      remaining = order
      panel_entries = 0
      alpha = (1.0_dp + SQRT(17.0_dp))/8.0_dp
      step = 0
      sign_accum = 1
      DO WHILE (remaining > 0)
         IF (pending == 0) THEN
            local_maxima = 0.0_dp
            candidate = HUGE(0_int_8)
            invalid = 0
            stored = 0
            CALL dbcsr_iterator_start(iterator, matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iterator))
               CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=row, col_offset=col)
               stored = stored + SIZE(block, KIND=int_8)
               IF (.NOT. ALL(ieee_is_finite(block))) invalid = 1
               DO j = 1, SIZE(block, 2)
                  IF (.NOT. active(col + j - 1)) CYCLE
                  DO i = 1, SIZE(block, 1)
                     IF (.NOT. active(row + i - 1)) CYCLE
                     IF (row + i < col + j) CYCLE
                     k = 2
                     IF (row + i == col + j) k = 1
                     IF (ABS(block(i, j)) < local_maxima(k)) CYCLE
                     key = INT(row + i - 1, int_8)
                     IF (k == 2) key = key + INT(order, int_8)*INT(col + j - 2, int_8)
                     IF (ABS(block(i, j)) > local_maxima(k)) THEN
                        local_maxima(k) = ABS(block(i, j))
                        candidate(k) = key
                     ELSE
                        candidate(k) = MIN(candidate(k), key)
                     END IF
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iterator)
            CALL reserve_buffers(stored + panel_entries + reserved, factor, para_env, status)
            IF (status /= 0) EXIT
            new_entries = stored
            CALL para_env%sum(stored)
            factor%workspace_entries = MAX(factor%workspace_entries, stored)
            CALL para_env%max(invalid)
            maxima = local_maxima
            CALL para_env%max(maxima)
            status = -4
            IF (invalid /= 0) EXIT
            status = 1
            IF (MAXVAL(maxima) <= bound) EXIT
            IF (skew_mode .AND. maxima(1) > bound) THEN
               status = -1
               EXIT
            END IF
            ! Bunch-Parlett selection bounds multipliers and forces indefinite 2x2 pivots.
            width = 1
            IF (maxima(1) < alpha*maxima(2)) width = 2
            IF (skew_mode) width = 2
            ! Retain only ranks with a global maximum and break ties in original column order.
            WHERE (local_maxima /= maxima) candidate = HUGE(0_int_8)
            CALL para_env%min(candidate)
            p = 0
            IF (width == 1) THEN
               p(1) = INT(candidate(1))
            ELSE
               p(1) = INT(MOD(candidate(2) - 1, INT(order, int_8))) + 1
               p(2) = INT((candidate(2) - 1)/INT(order, int_8)) + 1
            END IF
            CALL get_columns(matrix, p(:width), para_env, columns(:, :width))
         ELSE
            CALL panel_pivot(matrix, active, left(:, :pending), right(:, :pending), skew_mode, alpha, bound, &
                             para_env, p, width, columns)
            IF (width == 0) THEN
               CALL flush_panel(matrix, order, pending, left, right, skew_mode, para_env, &
                                new_entries, reserved + panel_entries, factor, status)
               IF (status /= 0) EXIT
               pending = 0
               CYCLE
            END IF
         END IF
         status = 1
         d = 0.0_dp
         inverse = 0.0_dp
         DO i = 1, width
            d(i, :width) = columns(p(i), :width)
         END DO
         IF (skew_mode) THEN
            IF (ABS(d(1, 2)) <= bound) EXIT
            IF (MAXVAL(ABS(d + TRANSPOSE(d))) > bound) THEN
               status = -4
               EXIT
            END IF
            inverse(1, 2) = -1.0_dp/d(1, 2)
            inverse(2, 1) = -inverse(1, 2)
            ! Removing pivots in this order permutes the active original indices.
            parity = COUNT(active(:p(1) - 1)) + COUNT(active(:p(2) - 1))
            IF (p(1) < p(2)) parity = parity - 1
            IF (MOD(parity, 2) /= 0) sign_accum = -sign_accum
            IF (d(1, 2) < 0.0_dp) sign_accum = -sign_accum
         ELSE IF (width == 1) THEN
            eigenvalues(1) = d(1, 1)
            IF (ABS(eigenvalues(1)) <= bound) EXIT
            inverse(1, 1) = 1.0_dp/d(1, 1)
         ELSE
            CALL dlae2(d(1, 1), d(1, 2), d(2, 2), eigenvalues(1), eigenvalues(2))
            IF (MINVAL(ABS(eigenvalues)) <= bound) EXIT
            scale = MAXVAL(ABS(d))
            determinant = (d(1, 1)/scale)*(d(2, 2)/scale) - (d(1, 2)/scale)**2
            inverse = RESHAPE([d(2, 2)/scale, -d(1, 2)/scale, -d(1, 2)/scale, d(1, 1)/scale], [2, 2])
            inverse = inverse/(determinant*scale)
         END IF
         status = -4
         IF (.NOT. ALL(ieee_is_finite(inverse))) EXIT
         IF (.NOT. skew_mode) negative = negative + COUNT(eigenvalues(:width) < 0.0_dp)
         active(p(:width)) = .FALSE.
         DO i = 1, order
            IF (.NOT. active(i)) columns(i, :width) = 0.0_dp
         END DO
         multipliers(:, :width) = MATMUL(columns(:, :width), inverse(:width, :width))
         step = step + 1
         nrows = 0
         DO i = 1, order
            IF (MOD((i - 1)/tile_size, para_env%num_pe) /= para_env%mepos) CYCLE
            IF (ANY(multipliers(i, :width) /= 0.0_dp)) nrows = nrows + 1
         END DO
         factor%entries = factor%entries + INT(nrows, int_8)*width
         IF (MOD((p(1) - 1)/tile_size, para_env%num_pe) == para_env%mepos) THEN
            factor%entries = factor%entries + width*(width + 1)/2
         END IF
         IF (retain) THEN
            ! Retained factors and the delayed Schur update share the memory budget.
            CALL reserve_buffers(new_entries + panel_entries + INT(nrows, int_8)*width + reserved, &
                                 factor, para_env, status)
            IF (status /= 0) EXIT
            factor%panels(step)%width = width
            factor%panels(step)%pivot = p
            factor%panels(step)%inverse = inverse
            ALLOCATE (factor%panels(step)%rows(nrows), factor%panels(step)%values(nrows, width))
            nrows = 0
            DO i = 1, order
               IF (MOD((i - 1)/tile_size, para_env%num_pe) /= para_env%mepos) CYCLE
               IF (.NOT. ANY(multipliers(i, :width) /= 0.0_dp)) CYCLE
               nrows = nrows + 1
               factor%panels(step)%rows(nrows) = i
               factor%panels(step)%values(nrows, :) = multipliers(i, :width)
            END DO
            panel_entries = panel_entries + INT(nrows, int_8)*width
         END IF
         remaining = remaining - width
         IF (capacity == 0) THEN
            CALL flush_panel(matrix, order, width, multipliers, columns, skew_mode, para_env, &
                             new_entries, reserved + panel_entries, factor, status)
         ELSE
            left(:, pending + 1:pending + width) = multipliers(:, :width)
            right(:, pending + 1:pending + width) = columns(:, :width)
            pending = pending + width
            IF (pending + 2 <= capacity .AND. remaining > 0) CYCLE
            ! The eliminated rows no longer participate in the Schur complement.
            DO i = 1, order
               IF (active(i)) CYCLE
               left(i, :pending) = 0.0_dp
               right(i, :pending) = 0.0_dp
            END DO
            CALL flush_panel(matrix, order, pending, left, right, skew_mode, para_env, &
                             new_entries, reserved + panel_entries, factor, status)
            pending = 0
         END IF
         IF (status /= 0) EXIT
         status = 0
      END DO
      factor%steps = step
      IF (retain) factor%retained_entries = 4_int_8*order + panel_entries
      CALL para_env%sum(factor%entries)
      CALL para_env%max(factor%peak_memory_mb)
      CALL para_env%max(factor%peak_memory_bytes)
      CALL dbcsr_release(matrix)
      IF (remaining > 0 .OR. status /= 0) THEN
         factor%valid = .FALSE.
         RETURN
      END IF
      factor%valid = retain
      IF (skew_mode .AND. PRESENT(pf_sign)) pf_sign = sign_accum
      status = 0
   END SUBROUTINE localizer_factorize

! **************************************************************************************************
!> \brief Right-looking block LDL on distributed lower DBCSR tiles. Reject unsafe local pivots.
!> \param rows Local COO rows
!> \param cols Local COO columns
!> \param values Lower triangle, with additive duplicates
!> \param para_env Matrix communicator
!> \param factor Scale, storage budget and optional block factors
!> \param negative Negative inertia for a completed factorization
!> \param status 0 resolved, 1 not positive definite, negative requests global pivoting
!> \param retain Save panel multipliers and factored diagonal blocks for solves
!> \param check_spd Only check whether a non-retained metric is positive definite
!> \param bound Relative pivot floor
!> \param plan Optional filled block pattern for sparse pencils
! **************************************************************************************************
   SUBROUTINE distributed_block_ldl(rows, cols, values, para_env, factor, negative, status, retain, check_spd, bound, plan)
      INTEGER, INTENT(IN)                                :: rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(localizer_factor_type), INTENT(INOUT)         :: factor
      INTEGER, INTENT(OUT)                               :: negative, status
      LOGICAL, INTENT(IN)                                :: retain, check_spd
      REAL(dp), INTENT(IN)                               :: bound
      TYPE(localizer_pattern_type), INTENT(IN), OPTIONAL :: plan

      INTEGER                                            :: bs, capacity, col, first, i, info, j, k, &
                                                            last, m, n, nb, nc, np, nr, offset, &
                                                            owner, packed, pass, row, start, t, &
                                                            trial_negative, width
      INTEGER(int_8)                                     :: reserved, stored
      INTEGER, ALLOCATABLE                               :: ipiv(:), sizes(:), slots(:)
      LOGICAL                                            :: found, predicted, symbolic, test_spd
      LOGICAL, ALLOCATABLE                               :: active(:)
      REAL(dp)                                           :: eigen(2), growth
      REAL(dp), ALLOCATABLE                              :: diagonal(:, :), multipliers(:, :), &
                                                            update(:, :), work(:)
      REAL(dp), ALLOCATABLE, TARGET                      :: storage(:)
      REAL(dp), CONTIGUOUS, POINTER                      :: column(:, :)
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(dbcsr_type)                                   :: matrix

      n = factor%order
      symbolic = .FALSE.
      IF (PRESENT(plan)) symbolic = ALLOCATED(plan%front)
      bs = ldl_tile
      IF (symbolic) bs = plan%tile
      factor%tile = bs
      nb = (n - 1)/bs + 1
      np = para_env%num_pe
      negative = 0
      test_spd = check_spd .AND. .NOT. retain
      capacity = bs*MERGE(1, MIN(max_pivot_tiles, nb), test_spd)
      ALLOCATE (sizes(nb), active(nb), ipiv(capacity), slots(nb))
      sizes = bs
      sizes(nb) = n - (nb - 1)*bs
      m = SUM(sizes(para_env%mepos + 1:nb:np))
      reserved = (INT(n, int_8) + m + capacity + 64)*capacity + bs**2
      CALL reserve_buffers(reserved, factor, para_env, status)
      IF (status /= 0) RETURN
      IF (symbolic) THEN
         ! Store the upper triangle by block row. Each sparse pivot panel has one owner.
         CALL import_matrix(n, cols, rows, values/factor%scale, para_env, matrix, .FALSE., factor%memory_limit, &
                            reserved, stored, status, lower_block_size=bs)
      ELSE
         CALL import_matrix(n, rows, cols, values/factor%scale, para_env, matrix, .FALSE., factor%memory_limit, &
                            reserved, stored, status, lower_block_size=bs)
      END IF
      IF (status /= 0) THEN
         CALL dbcsr_release(matrix)
         RETURN
      END IF
      IF (symbolic) THEN
         stored = 0
         DO col = para_env%mepos + 1, nb, np
            stored = stored + INT(sizes(col), int_8)*SUM(sizes(plan%front(col)%rows))
         END DO
      END IF
      CALL reserve_buffers(stored + reserved, factor, para_env, status)
      IF (status /= 0) THEN
         CALL dbcsr_release(matrix)
         RETURN
      END IF
      ALLOCATE (storage(INT(capacity, int_8)*n), multipliers(capacity, m), diagonal(capacity, capacity), &
                update(bs, bs), work(64*capacity))
      IF (retain) ALLOCATE (factor%panels(nb))
      IF (symbolic) THEN
         ! Reserve the complete symbolic fill once, including entries zero at this shift.
         update = 0.0_dp
         DO col = para_env%mepos + 1, nb, np
            DO t = 1, SIZE(plan%front(col)%rows)
               row = plan%front(col)%rows(t)
               CALL dbcsr_get_block_p(matrix, col, row, block, found=found)
               IF (.NOT. found) CALL dbcsr_put_block(matrix, col, row, update(:sizes(col), :sizes(row)))
            END DO
         END DO
         CALL dbcsr_finalize(matrix)
      END IF
      predicted = symbolic
      slots(:) = [((j - 1)*bs + 1, j=1, nb)]
      diagonal = 0.0_dp
      k = 1
      DO WHILE (k <= nb)
         status = -4
         first = (k - 1)*bs + 1
         ! Extend a weak pivot into adjacent tiles before falling back to unrestricted
         ! pivoting. Until acceptance the Schur complement and inertia are unchanged.
         DO last = k, MIN(nb, k + capacity/bs - 1)
            width = SUM(sizes(k:last))
            column(1:width, 1:n) => storage
            ! Merging adjacent pivots may create edges absent from the symbolic graph.
            ! Keep the accepted factors but discover subsequent fill numerically.
            IF (predicted .AND. last > k) THEN
               predicted = .FALSE.
               slots(:) = [((j - 1)*bs + 1, j=1, nb)]
            END IF
            IF (predicted) THEN
               owner = MOD(k - 1, np)
               slots = 0
               packed = 0
               DO t = 1, SIZE(plan%front(k)%rows)
                  row = plan%front(k)%rows(t)
                  slots(row) = packed + 1
                  IF (para_env%mepos == owner) THEN
                     CALL dbcsr_get_block_p(matrix, k, row, block, found=found)
                     column(:, packed + 1:packed + sizes(row)) = block
                  END IF
                  packed = packed + sizes(row)
               END DO
            ELSE IF (symbolic) THEN
               owner = MOD(k - 1, np)
               column(:, first:) = 0.0_dp
               DO col = k, last
                  IF (MOD(col - 1, np) /= para_env%mepos) CYCLE
                  offset = (col - k)*bs + 1
                  DO row = col, nb
                     CALL dbcsr_get_block_p(matrix, col, row, block, found=found)
                     IF (.NOT. found) CYCLE
                     start = slots(row)
                     column(offset:offset + sizes(col) - 1, start:start + sizes(row) - 1) = block
                  END DO
               END DO
               IF (last > k) CALL para_env%sum(column(:, first:))
               packed = n
            ELSE
               owner = para_env%source
               column(:, first:) = 0.0_dp
               DO col = k, last
                  offset = (col - k)*bs + 1
                  DO row = para_env%mepos + 1, nb, np
                     IF (row < col) CYCLE
                     CALL dbcsr_get_block_p(matrix, row, col, block, found=found)
                     IF (.NOT. found) CYCLE
                     start = (row - 1)*bs + 1
                     column(offset:offset + sizes(col) - 1, start:start + sizes(row) - 1) = TRANSPOSE(block)
                  END DO
               END DO
               CALL para_env%sum(column(:, first:))
               IF (.NOT. ALL(ieee_is_finite(column(:, first:)))) EXIT
            END IF
            trial_negative = negative
            ! Make one collective pivot decision, even with heterogeneous BLAS implementations.
            info = 0
            IF (para_env%mepos == owner) THEN
               diagonal(:width, :width) = TRANSPOSE(column(:width, slots(k):slots(k) + width - 1))
               IF (test_spd) THEN
                  CALL dpotrf('L', width, diagonal, capacity, info)
               ELSE
                  CALL dsytrf('L', width, diagonal, capacity, ipiv, work, SIZE(work), info)
               END IF
            END IF
            CALL para_env%bcast(info, owner)
            IF (info /= 0) THEN
               ! A failed leading principal minor suffices to reject a trial metric shift.
               IF (test_spd .AND. info > 0) status = 1
               CYCLE
            END IF
            IF (symbolic) THEN
               start = slots(k)
               IF (para_env%mepos == owner) column(:, start:start + width - 1) = diagonal(:width, :width)
               CALL para_env%bcast(column(:, start:packed), owner)
               IF (.NOT. ALL(ieee_is_finite(column(:, start:packed)))) EXIT
               diagonal(:width, :width) = column(:, start:start + width - 1)
            ELSE
               CALL para_env%bcast(diagonal(:, :width), owner)
            END IF
            IF (.NOT. ALL(ieee_is_finite(diagonal(:width, :width)))) EXIT
            IF (test_spd) THEN
               IF (ANY([(diagonal(i, i)**2 <= bound, i=1, width)])) EXIT
            ELSE
               CALL para_env%bcast(ipiv(:width), owner)
               i = 1
               DO WHILE (i <= width)
                  IF (ipiv(i) > 0) THEN
                     IF (ABS(diagonal(i, i)) <= bound) EXIT
                     IF (diagonal(i, i) < 0.0_dp) trial_negative = trial_negative + 1
                     i = i + 1
                  ELSE
                     CALL dlae2(diagonal(i, i), diagonal(i + 1, i), diagonal(i + 1, i + 1), eigen(1), eigen(2))
                     IF (MINVAL(ABS(eigen)) <= bound) EXIT
                     trial_negative = trial_negative + COUNT(eigen < 0.0_dp)
                     i = i + 2
                  END IF
               END DO
               IF (i <= width) CYCLE
            END IF
            m = 0
            active = .FALSE.
            DO row = last + 1, nb
               start = slots(row)
               IF (start == 0) CYCLE
               nr = sizes(row)
               active(row) = ANY(column(:, start:start + nr - 1) /= 0.0_dp)
               IF (.NOT. active(row) .OR. MOD(row - 1, np) /= para_env%mepos) CYCLE
               multipliers(:width, m + 1:m + nr) = column(:, start:start + nr - 1)
               m = m + nr
            END DO
            ! Solve D_kk L_ik^T = A_ik^T only for locally owned nonzero blocks.
            growth = 0.0_dp
            IF (m > 0) THEN
               IF (test_spd) THEN
                  CALL dpotrs('L', width, m, diagonal, capacity, multipliers, capacity, info)
               ELSE
                  CALL dsytrs('L', width, m, diagonal, capacity, ipiv, multipliers, capacity, info)
               END IF
               IF (info /= 0 .OR. .NOT. ALL(ieee_is_finite(multipliers(:width, :m)))) THEN
                  growth = HUGE(1.0_dp)
               ELSE
                  growth = MAXVAL(ABS(multipliers(:width, :m)))
               END IF
            END IF
            CALL para_env%max(growth)
            ! A poorly conditioned diagonal tile may require pivots outside this tile.
            IF (growth > REAL(bs, dp)) CYCLE
            negative = trial_negative
            status = 0
            EXIT
         END DO
         IF (status /= 0) EXIT
         factor%steps = factor%steps + 1
         IF (retain) factor%retained_entries = factor%retained_entries + INT(width, int_8)*(m + width)
         IF (MOD(k - 1, np) == para_env%mepos) factor%entries = factor%entries + width*(width + 1)/2
         factor%entries = factor%entries + INT(m, int_8)*width
         ! The symbolic fill is already reserved. Preflight dynamic fill before writing.
         DO pass = MERGE(2, 1, predicted), 2
            IF (pass == 2) THEN
               CALL reserve_buffers(reserved + stored + factor%retained_entries, factor, para_env, status)
               IF (status /= 0) EXIT
               IF (retain) THEN
                  ASSOCIATE (panel => factor%panels(factor%steps))
                     panel%width = width
                     panel%pivot(1) = first
                     ALLOCATE (panel%ipiv(width), panel%diagonal(width, width), panel%rows(m), panel%values(width, m))
                     panel%ipiv(:) = ipiv(:width)
                     panel%diagonal(:, :) = diagonal(:width, :width)
                     panel%values(:, :) = multipliers(:width, :m)
                  END ASSOCIATE
               END IF
            END IF
            offset = 1
            DO row = last + 1, nb
               IF (.NOT. active(row) .OR. MOD(row - 1, np) /= para_env%mepos) CYCLE
               nr = sizes(row)
               IF (pass == 2 .AND. retain) THEN
                  factor%panels(factor%steps)%rows(offset:offset + nr - 1) = [((row - 1)*bs + j, j=1, nr)]
               END IF
               DO col = MERGE(row, last + 1, symbolic), MERGE(nb, row, symbolic)
                  IF (.NOT. active(col)) CYCLE
                  nc = sizes(col)
                  CALL dbcsr_get_block_p(matrix, row, col, block, found=found)
                  IF (pass == 1) THEN
                     IF (.NOT. found) stored = stored + nr*nc
                     CYCLE
                  END IF
                  start = slots(col)
                  CALL dgemm('T', 'N', nr, nc, width, -1.0_dp, multipliers(1, offset), capacity, &
                             column(1, start), width, 0.0_dp, update, bs)
                  IF (found) THEN
                     block = block + update(:nr, :nc)
                  ELSE
                     CALL dbcsr_put_block(matrix, row, col, update(:nr, :nc))
                  END IF
               END DO
               offset = offset + nr
            END DO
         END DO
         IF (status /= 0) EXIT
         IF (.NOT. predicted) CALL dbcsr_finalize(matrix)
         k = last + 1
      END DO
      CALL dbcsr_release(matrix)
      CALL para_env%max(factor%peak_memory_bytes)
      CALL para_env%max(factor%peak_memory_mb)
      CALL para_env%sum(factor%entries)
      CALL para_env%sum(stored)
      factor%workspace_entries = stored
      IF (status /= 0) RETURN
      factor%valid = retain
   END SUBROUTINE distributed_block_ldl

! **************************************************************************************************
!> \brief Forward substitution, diagonal solves and transposed substitution for block LDL.
!> \param factor Retained diagonal pivots and local transposed multipliers
!> \param rhs Replicated right hand sides, overwritten by solutions
!> \param para_env Matrix communicator
!> \param status 0 success, -4 solve failure
! **************************************************************************************************
   SUBROUTINE solve_block_ldl(factor, rhs, para_env, status)
      TYPE(localizer_factor_type), INTENT(IN)            :: factor
      REAL(dp), INTENT(INOUT)                            :: rhs(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: first, info, j, k, last, m, nrhs, p, q, &
                                                            width
      REAL(dp), ALLOCATABLE                              :: local(:, :), pivot(:, :)

      nrhs = SIZE(rhs, 2)
      ALLOCATE (pivot(MIN(ldl_tile*max_pivot_tiles, factor%order), nrhs), local(factor%order, nrhs))
      status = -4
      DO k = 1, factor%steps
         ASSOCIATE (panel => factor%panels(k))
            width = panel%width
            first = panel%pivot(1)
            last = first + width - 1
            pivot = 0.0_dp
            DO p = first, last, factor%tile
               IF (MOD((p - 1)/factor%tile, para_env%num_pe) /= para_env%mepos) CYCLE
               q = MIN(last, p + factor%tile - 1)
               pivot(p - first + 1:q - first + 1, :) = rhs(p:q, :)
            END DO
            CALL para_env%sum(pivot)
            m = SIZE(panel%rows)
            IF (m > 0) THEN
               CALL dgemm('T', 'N', m, nrhs, width, -1.0_dp, panel%values, width, pivot, SIZE(pivot, 1), &
                          0.0_dp, local, factor%order)
               DO j = 1, nrhs
                  rhs(panel%rows, j) = rhs(panel%rows, j) + local(:m, j)
               END DO
            END IF
            CALL dsytrs('L', width, nrhs, panel%diagonal, width, panel%ipiv, pivot, SIZE(pivot, 1), info)
            IF (info /= 0) RETURN
            rhs(first:last, :) = pivot(:width, :)
         END ASSOCIATE
      END DO
      DO k = factor%steps, 1, -1
         ASSOCIATE (panel => factor%panels(k))
            width = panel%width
            first = panel%pivot(1)
            last = first + width - 1
            m = SIZE(panel%rows)
            pivot = 0.0_dp
            IF (m > 0) THEN
               DO j = 1, nrhs
                  local(:m, j) = rhs(panel%rows, j)
               END DO
               CALL dgemm('N', 'N', width, nrhs, m, 1.0_dp, panel%values, width, local, factor%order, &
                          0.0_dp, pivot, SIZE(pivot, 1))
            END IF
            CALL para_env%sum(pivot)
            rhs(first:last, :) = rhs(first:last, :) - pivot(:width, :)
         END ASSOCIATE
      END DO
      info = MERGE(0, 1, ALL(ieee_is_finite(rhs)))
      CALL para_env%max(info)
      IF (info == 0) status = 0
   END SUBROUTINE solve_block_ldl

! **************************************************************************************************
!> \brief Route additive COO entries directly to DBCSR row-tile owners, without gathering.
!> \param order Matrix order
!> \param rows Lower-triangle rows
!> \param cols Lower-triangle columns
!> \param values Normalized entries
!> \param para_env Communicator
!> \param matrix New distributed matrix
!> \param skew Mirror lower entries with a minus sign
!> \param limit Numerical matrix/work byte limit per rank
!> \param reserved Other numerical buffers reserved by caller
!> \param stored Number of local matrix scalar slots
!> \param status 0 success, -6 requested numerical storage exceeds limit
!> \param lower_block_size If present, store only the lower triangle in tiles of this size
! **************************************************************************************************
   SUBROUTINE import_matrix(order, rows, cols, values, para_env, matrix, skew, limit, reserved, stored, status, lower_block_size)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix
      LOGICAL, INTENT(IN)                                :: skew
      INTEGER(int_8), INTENT(IN)                         :: limit, reserved
      INTEGER(int_8), INTENT(OUT)                        :: stored
      INTEGER, INTENT(OUT)                               :: status
      INTEGER, INTENT(IN), OPTIONAL                      :: lower_block_size

      INTEGER                                            :: bs, bucket, col, dest, i, invalid, ir, &
                                                            jc, mirror, nb, nmirror, np, pass, &
                                                            row, slot
      INTEGER(int_8)                                     :: nbuckets
      INTEGER(int_8), ALLOCATABLE                        :: keys(:)
      INTEGER, ALLOCATABLE :: key_order(:), offsets(:), position(:), recv_count(:), recv_disp(:), &
         recv_index(:, :), send_count(:), send_disp(:), send_index(:, :)
      INTEGER, CONTIGUOUS, POINTER                       :: col_dist(:), row_dist(:), sizes(:)
      INTEGER, POINTER                                   :: grid(:, :)
      REAL(dp), ALLOCATABLE                              :: buffer(:, :), recv_value(:), &
                                                            send_value(:)
      TYPE(dbcsr_distribution_type)                      :: distribution

      bs = tile_size
      nmirror = 2
      IF (PRESENT(lower_block_size)) THEN
         bs = lower_block_size
         nmirror = 1
      END IF
      ALLOCATE (buffer(bs, bs))
      np = para_env%num_pe
      nb = (order - 1)/bs + 1
      ALLOCATE (grid(0:np - 1, 0:0), row_dist(nb), col_dist(nb), sizes(nb))
      grid(:, 0) = [(i, i=0, np - 1)]
      row_dist = [(MOD(i - 1, np), i=1, nb)]
      col_dist = 0
      sizes = bs
      sizes(nb) = order - (nb - 1)*bs
      CALL dbcsr_distribution_new(distribution, group=para_env%get_handle(), pgrid=grid, &
                                  row_dist=row_dist, col_dist=col_dist)
      CALL dbcsr_create(matrix, 'LOCALIZER SCHUR', distribution, dbcsr_type_no_symmetry, sizes, sizes)
      CALL dbcsr_work_create(matrix, work_mutable=.TRUE.)
      CALL dbcsr_distribution_release(distribution)
      ALLOCATE (send_count(0:np - 1), recv_count(0:np - 1), send_disp(0:np - 1), &
                recv_disp(0:np - 1), position(0:np - 1))
      send_count = 0
      send_disp = 0
      DO pass = 1, 2
         position(:) = send_disp
         DO i = 1, SIZE(values)
            IF (values(i) == 0.0_dp) CYCLE
            DO mirror = 1, nmirror
               IF (mirror == 2 .AND. rows(i) == cols(i)) CYCLE
               row = rows(i)
               col = cols(i)
               IF (mirror == 2) THEN
                  row = cols(i)
                  col = rows(i)
               END IF
               dest = MOD((row - 1)/bs, np)
               IF (pass == 1) THEN
                  send_count(dest) = send_count(dest) + 1
               ELSE
                  position(dest) = position(dest) + 1
                  slot = position(dest)
                  send_index(:, slot) = [row, col]
                  send_value(slot) = values(i)
                  IF (skew .AND. mirror == 2) send_value(slot) = -values(i)
               END IF
            END DO
         END DO
         IF (pass == 1) THEN
            CALL para_env%alltoall(send_count, recv_count, 1)
            send_disp(0) = 0
            recv_disp(0) = 0
            DO i = 1, np - 1
               send_disp(i) = send_disp(i - 1) + send_count(i - 1)
               recv_disp(i) = recv_disp(i - 1) + recv_count(i - 1)
            END DO
            ALLOCATE (send_index(2, MAX(1, SUM(send_count))), recv_index(2, MAX(1, SUM(recv_count))), &
                      send_value(MAX(1, SUM(send_count))), recv_value(MAX(1, SUM(recv_count))))
         END IF
      END DO
      CALL para_env%alltoall(send_index, 2*send_count, 2*send_disp, recv_index, 2*recv_count, 2*recv_disp)
      CALL para_env%alltoall(send_value, send_count, send_disp, recv_value, recv_count, recv_disp)
      DEALLOCATE (send_index, send_value)
      ALLOCATE (keys(SUM(recv_count)), key_order(SUM(recv_count)))
      ! Stable counting sort for populated tile grids. For very sparse matrices keep storage linear in nnz.
      nbuckets = INT((nb - 1)/np + 1, int_8)*nb
      IF (nbuckets <= SIZE(keys)) THEN
         ALLOCATE (offsets(nbuckets))
         offsets = 0
         DO i = 1, SIZE(keys)
            row = (recv_index(1, i) - 1)/bs
            col = (recv_index(2, i) - 1)/bs + 1
            bucket = (row/np)*nb + col
            offsets(bucket) = offsets(bucket) + 1
         END DO
         DO i = 2, SIZE(offsets)
            offsets(i) = offsets(i) + offsets(i - 1)
         END DO
         DO i = SIZE(keys), 1, -1
            row = (recv_index(1, i) - 1)/bs
            col = (recv_index(2, i) - 1)/bs + 1
            bucket = (row/np)*nb + col
            slot = offsets(bucket)
            offsets(bucket) = slot - 1
            keys(slot) = INT(row, int_8)*nb + col
            key_order(slot) = i
         END DO
         DEALLOCATE (offsets)
      ELSE
         DO i = 1, SIZE(keys)
            row = (recv_index(1, i) - 1)/bs
            col = (recv_index(2, i) - 1)/bs + 1
            keys(i) = INT(row, int_8)*nb + col
         END DO
         IF (SIZE(keys) > 0) CALL sort(keys, SIZE(keys), key_order)
      END IF
      stored = 0
      DO i = 1, SIZE(keys)
         IF (i > 1) THEN
            IF (keys(i) == keys(i - 1)) CYCLE
         END IF
         row = INT((keys(i) - 1)/nb) + 1
         col = INT(MOD(keys(i) - 1, INT(nb, int_8))) + 1
         stored = stored + INT(sizes(row), int_8)*sizes(col)
      END DO
      invalid = MERGE(1, 0, stored + reserved > limit/8_int_8)
      CALL para_env%max(invalid)
      status = -6
      IF (invalid /= 0) THEN
         DEALLOCATE (grid, row_dist, col_dist, sizes)
         RETURN
      END IF
      ! Use the stable tile ordering above to accumulate duplicates in arrival order.
      buffer = 0.0_dp
      DO i = 1, SIZE(keys)
         slot = key_order(i)
         ir = MOD(recv_index(1, slot) - 1, bs) + 1
         jc = MOD(recv_index(2, slot) - 1, bs) + 1
         buffer(ir, jc) = buffer(ir, jc) + recv_value(slot)
         IF (i < SIZE(keys)) THEN
            IF (keys(i + 1) == keys(i)) CYCLE
         END IF
         row = INT((keys(i) - 1)/nb) + 1
         col = INT(MOD(keys(i) - 1, INT(nb, int_8))) + 1
         CALL dbcsr_put_block(matrix, row, col, buffer(:sizes(row), :sizes(col)))
         buffer = 0.0_dp
      END DO
      CALL dbcsr_finalize(matrix)
      DEALLOCATE (grid, row_dist, col_dist, sizes)
      status = 0
   END SUBROUTINE import_matrix

! **************************************************************************************************
!> \brief Check collective numerical buffer budget before allocating matrix fill or factor panels.
!> \param entries Local numerical scalar slots
!> \param factor Factor context and accepted peak bytes
!> \param para_env Communicator
!> \param status 0 accepted, -6 rejected before allocation
! **************************************************************************************************
   SUBROUTINE reserve_buffers(entries, factor, para_env, status)
      INTEGER(int_8), INTENT(IN)                         :: entries
      TYPE(localizer_factor_type), INTENT(INOUT)         :: factor
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: invalid

      invalid = MERGE(1, 0, entries > factor%memory_limit/8_int_8)
      CALL para_env%max(invalid)
      status = -6
      IF (invalid /= 0) RETURN
      factor%peak_memory_bytes = MAX(factor%peak_memory_bytes, 8_int_8*entries)
      factor%peak_memory_mb = REAL(factor%peak_memory_bytes, dp)/1048576.0_dp
      status = 0
   END SUBROUTINE reserve_buffers

! **************************************************************************************************
!> \brief Rook pivot on the delayed Schur complement. A zero width requests complete pivoting.
!> \param matrix Distributed matrix at the start of this panel
!> \param active Uneliminated indices
!> \param left Elimination multipliers for the pending pivots
!> \param right Corresponding pivot columns
!> \param skew Use the skew Schur complement
!> \param alpha Diagonal dominance threshold
!> \param bound Numerical pivot floor
!> \param para_env Row-tile communicator
!> \param p Pivot indices
!> \param width Number of accepted pivots
!> \param columns Corrected columns for the accepted pivot
! **************************************************************************************************
   SUBROUTINE panel_pivot(matrix, active, left, right, skew, alpha, bound, para_env, p, width, columns)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      LOGICAL, INTENT(IN)                                :: active(:)
      REAL(dp), INTENT(IN)                               :: left(:, :), right(:, :)
      LOGICAL, INTENT(IN)                                :: skew
      REAL(dp), INTENT(IN)                               :: alpha, bound
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: p(2), width
      REAL(dp), INTENT(OUT)                              :: columns(:, :)

      INTEGER                                            :: i, j, k, trial
      REAL(dp)                                           :: off, previous

      width = 0
      p = 0
      j = FINDLOC(active, .TRUE., DIM=1)
      previous = 0.0_dp
      ! After a short rook search, flush the panel instead of chasing weak columns.
      DO trial = 1, 8
         k = MIN(trial, 2)
         p(k) = j
         CALL get_columns(matrix, p(k:k), para_env, columns(:, k:k))
         CALL dgemv('N', SIZE(active), SIZE(left, 2), MERGE(1.0_dp, -1.0_dp, skew), left, &
                    SIZE(active), right(j, :), 1, 1.0_dp, columns(:, k), 1)
         WHERE (.NOT. active) columns(:, k) = 0.0_dp
         IF (.NOT. ALL(ieee_is_finite(columns(:, k)))) RETURN
         i = MAXLOC(ABS(columns(:, k)), DIM=1)
         off = ABS(columns(i, k))
         IF (off <= bound) RETURN
         IF (.NOT. skew .AND. ABS(columns(j, k)) >= alpha*off) THEN
            IF (k == 2) columns(:, 1) = columns(:, 2)
            p(1) = j
            width = 1
            RETURN
         END IF
         IF (i == j) RETURN
         IF (trial > 1 .AND. off <= previous*(1.0_dp + 16.0_dp*EPSILON(1.0_dp))) THEN
            IF (ABS(columns(p(1), 2)) < alpha*off) RETURN
            width = 2
            RETURN
         END IF
         IF (k == 2) THEN
            columns(:, 1) = columns(:, 2)
            p(1) = j
         END IF
         previous = off
         j = i
      END DO
   END SUBROUTINE panel_pivot

! **************************************************************************************************
!> \brief Commit the pending rank-k update once, with no numerical dropping or unaccounted fill.
!> \param matrix Schur complement
!> \param order Scalar order
!> \param width Number of accumulated columns
!> \param left Elimination multipliers
!> \param right Corresponding pivot columns
!> \param skew Use the skew Schur complement
!> \param para_env Row-tile communicator
!> \param stored Local matrix slots before this update
!> \param reserved Panel and work buffers
!> \param factor Memory accounting
!> \param status Error status
! **************************************************************************************************
   SUBROUTINE flush_panel(matrix, order, width, left, right, skew, para_env, stored, reserved, factor, status)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, INTENT(IN)                                :: order, width
      REAL(dp), INTENT(IN)                               :: left(order, width), right(order, width)
      LOGICAL, INTENT(IN)                                :: skew
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER(int_8), INTENT(IN)                         :: stored, reserved
      TYPE(localizer_factor_type), INTENT(INOUT)         :: factor
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: col, first, i, j, last, local_rows, nb, &
                                                            nc, ncol, nr, nrow, pass, row, start
      INTEGER(int_8)                                     :: entries
      INTEGER, ALLOCATABLE                               :: col_tiles(:), row_tiles(:)
      LOGICAL                                            :: found
      REAL(dp)                                           :: buffer(tile_size, tile_size)
      REAL(dp), POINTER                                  :: block(:, :)

      nb = (order - 1)/tile_size + 1
      ALLOCATE (row_tiles(nb), col_tiles(nb))
      ! The same active tiles determine both the exact fill budget and the numerical update.
      nrow = 0
      ncol = 0
      local_rows = 0
      DO i = 1, nb
         first = (i - 1)*tile_size + 1
         last = MIN(first + tile_size - 1, order)
         IF (ANY(right(first:last, :) /= 0.0_dp)) THEN
            ncol = ncol + 1
            col_tiles(ncol) = i
         END IF
         IF (MOD(i - 1, para_env%num_pe) /= para_env%mepos) CYCLE
         local_rows = local_rows + last - first + 1
         IF (ANY(left(first:last, :) /= 0.0_dp)) THEN
            nrow = nrow + 1
            row_tiles(nrow) = i
         END IF
      END DO

      entries = stored
      DO pass = 1, 2
         IF (pass == 2) THEN
            CALL reserve_buffers(entries + reserved, factor, para_env, status)
            IF (status /= 0) RETURN
         ELSE IF (stored == INT(local_rows, int_8)*order) THEN
            CYCLE
         END IF
         DO i = 1, nrow
            row = row_tiles(i)
            first = (row - 1)*tile_size + 1
            nr = MIN(tile_size, order - first + 1)
            DO j = 1, ncol
               col = col_tiles(j)
               start = (col - 1)*tile_size + 1
               nc = MIN(tile_size, order - start + 1)
               CALL dbcsr_get_block_p(matrix, row, col, block, found=found)
               IF (pass == 1) THEN
                  IF (.NOT. found) entries = entries + nr*nc
                  CYCLE
               END IF
               CALL dgemm('N', 'T', nr, nc, width, MERGE(1.0_dp, -1.0_dp, skew), left(first, 1), order, &
                          right(start, 1), order, 0.0_dp, buffer, tile_size)
               IF (found) THEN
                  block = block + buffer(:nr, :nc)
               ELSE
                  CALL dbcsr_put_block(matrix, row, col, buffer(:nr, :nc))
               END IF
            END DO
         END DO
      END DO
      CALL dbcsr_finalize(matrix)
   END SUBROUTINE flush_panel

! **************************************************************************************************
!> \brief Validate additive full COO collectively and extract its projected skew lower triangle.
!> \param order Even scalar dimension
!> \param rows Distributed full COO rows
!> \param cols Distributed full COO columns
!> \param values Additive entries, neither triangle is assumed complete on any rank
!> \param para_env Communicator
!> \param tolerance Relative infinity-norm skew defect tolerance
!> \param lower_rows Owned lower-triangle coordinates
!> \param lower_cols Owned lower-triangle coordinates
!> \param lower_values Projected values normalized by a positive input scale
!> \param defect Infinity norm of discarded symmetric part, in the same normalization
!> \param peak Peak accepted numerical matrix/work bytes per rank
!> \param status 0 success, 1 zero matrix, -1 input or structure, -6 numerical memory limit
!> \param limit Numerical buffer byte limit, excluding COO routing and metadata
! **************************************************************************************************
   SUBROUTINE localizer_skew_coo(order, rows, cols, values, para_env, tolerance, lower_rows, lower_cols, &
                                 lower_values, defect, peak, status, limit)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: lower_rows(:), lower_cols(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: lower_values(:)
      REAL(dp), INTENT(OUT)                              :: defect
      INTEGER(int_8), INTENT(OUT)                        :: peak
      INTEGER, INTENT(OUT)                               :: status
      INTEGER(int_8), INTENT(IN)                         :: limit

      INTEGER                                            :: col, dimensions(2), i, invalid, j, k, &
                                                            pass, row
      INTEGER(int_8)                                     :: limits(2), reserved, stored
      INTEGER, ALLOCATABLE                               :: canonical_cols(:), canonical_rows(:)
      REAL(dp)                                           :: norm, scale, tolerances(2)
      REAL(dp), ALLOCATABLE                              :: canonical(:), row_norm(:)
      REAL(dp), POINTER                                  :: block(:, :)
      TYPE(dbcsr_iterator_type)                          :: iterator
      TYPE(dbcsr_type)                                   :: matrix

      defect = 0.0_dp
      peak = 0
      status = -1
      invalid = 0
      IF (order < 2 .OR. MOD(order, 2) /= 0 .OR. limit <= 0) invalid = 1
      IF (SIZE(rows) /= SIZE(cols) .OR. SIZE(rows) /= SIZE(values)) invalid = 1
      IF (ANY(rows < 1) .OR. ANY(rows > order) .OR. ANY(cols < 1) .OR. ANY(cols > order)) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(values)) .OR. .NOT. ieee_is_finite(tolerance)) invalid = 1
      IF (tolerance <= 0.0_dp .OR. tolerance >= 1.0_dp) invalid = 1
      CALL para_env%max(invalid)
      IF (invalid /= 0) RETURN
      dimensions = order
      limits = limit
      tolerances = tolerance
      CALL para_env%min(dimensions(1))
      CALL para_env%max(dimensions(2))
      CALL para_env%min(limits(1))
      CALL para_env%max(limits(2))
      CALL para_env%min(tolerances(1))
      CALL para_env%max(tolerances(2))
      IF (dimensions(1) /= dimensions(2) .OR. limits(1) /= limits(2) .OR. tolerances(1) /= tolerances(2)) RETURN
      scale = 0.0_dp
      IF (SIZE(values) > 0) scale = MAXVAL(ABS(values))
      CALL para_env%max(scale)
      status = 1
      IF (scale <= TINY(1.0_dp)) RETURN
      reserved = INT(order, int_8) + tile_size**2
      status = -6
      IF (reserved > limit/8_int_8) RETURN
      ALLOCATE (canonical_rows(SIZE(rows)), canonical_cols(SIZE(rows)), canonical(SIZE(values)), row_norm(order))
      peak = 8_int_8*reserved
      canonical_rows(:) = MAX(rows, cols)
      canonical_cols(:) = MIN(rows, cols)
      DO pass = 1, 2
         canonical(:) = 0.5_dp*(values/scale)
         IF (pass == 1) THEN
            WHERE (rows == cols) canonical = values/scale
         ELSE
            WHERE (rows < cols) canonical = -canonical
            WHERE (rows == cols) canonical = 0.0_dp
         END IF
         CALL import_matrix(order, canonical_rows, canonical_cols, canonical, para_env, matrix, pass == 2, &
                            limit, reserved, stored, status)
         IF (status /= 0) THEN
            CALL dbcsr_release(matrix)
            EXIT
         END IF
         peak = MAX(peak, 8_int_8*(stored + reserved))
         row_norm = 0.0_dp
         k = 0
         invalid = 0
         CALL dbcsr_iterator_start(iterator, matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iterator))
            CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=row, col_offset=col)
            IF (.NOT. ALL(ieee_is_finite(block))) invalid = 1
            row_norm(row:row + SIZE(block, 1) - 1) = row_norm(row:row + SIZE(block, 1) - 1) + SUM(ABS(block), DIM=2)
            IF (pass == 1) CYCLE
            DO j = 1, SIZE(block, 2)
               DO i = 1, SIZE(block, 1)
                  IF (row + i > col + j .AND. block(i, j) /= 0.0_dp) k = k + 1
               END DO
            END DO
         END DO
         CALL dbcsr_iterator_stop(iterator)
         CALL para_env%sum(row_norm)
         CALL para_env%max(invalid)
         norm = MAXVAL(row_norm)
         IF (pass == 1) THEN
            defect = norm
         ELSE
            status = -1
            IF (invalid == 0 .AND. defect <= tolerance*norm) THEN
               status = 1
               IF (norm > TINY(1.0_dp)) THEN
                  ALLOCATE (lower_rows(k), lower_cols(k), lower_values(k))
                  k = 0
                  CALL dbcsr_iterator_start(iterator, matrix)
                  DO WHILE (dbcsr_iterator_blocks_left(iterator))
                     CALL dbcsr_iterator_next_block(iterator, block=block, row_offset=row, col_offset=col)
                     DO j = 1, SIZE(block, 2)
                        DO i = 1, SIZE(block, 1)
                           IF (row + i <= col + j .OR. block(i, j) == 0.0_dp) CYCLE
                           k = k + 1
                           lower_rows(k) = row + i - 1
                           lower_cols(k) = col + j - 1
                           lower_values(k) = block(i, j)
                        END DO
                     END DO
                  END DO
                  CALL dbcsr_iterator_stop(iterator)
                  status = 0
               END IF
            END IF
         END IF
         CALL dbcsr_release(matrix)
         IF (invalid /= 0) THEN
            status = -1
            EXIT
         END IF
      END DO
      CALL para_env%max(peak)
   END SUBROUTINE localizer_skew_coo

! **************************************************************************************************
!> \brief Distributed real Pfaffian sign with pivoting and independent solve probes.
!> \param order Even matrix dimension
!> \param rows Distributed additive full COO rows
!> \param cols Distributed additive full COO columns
!> \param values Real skew matrix entries
!> \param para_env Communicator
!> \param tolerance Structure, pivot and relative solve tolerance
!> \param sign Pfaffian sign, zero if unresolved or rejected
!> \param residual Largest independent solve relative residual
!> \param fill Stored factor scalar entries over all ranks
!> \param status 0 success, 1 unresolved, -1 input, -4 numerical failure, -6 memory limit
!> \param limit Per-rank numerical matrix/panel/work bytes, excluding COO and metadata
!> \param peak Peak accepted numerical buffer bytes
! **************************************************************************************************
   SUBROUTINE localizer_dbcsr_pfaffian(order, rows, cols, values, para_env, tolerance, sign, residual, &
                                       fill, status, limit, peak)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: sign
      REAL(dp), INTENT(OUT)                              :: residual
      INTEGER(int_8), INTENT(OUT)                        :: fill
      INTEGER, INTENT(OUT)                               :: status
      INTEGER(int_8), INTENT(IN)                         :: limit
      INTEGER(int_8), INTENT(OUT)                        :: peak

      INTEGER, ALLOCATABLE                               :: lower_cols(:), lower_rows(:)
      REAL(dp)                                           :: defect
      REAL(dp), ALLOCATABLE                              :: lower_values(:)

      sign = 0
      residual = 0.0_dp
      fill = 0
      CALL localizer_skew_coo(order, rows, cols, values, para_env, tolerance, lower_rows, lower_cols, &
                              lower_values, defect, peak, status, limit)
      IF (status /= 0) RETURN
      CALL localizer_lower_pfaffian(order, lower_rows, lower_cols, lower_values, para_env, tolerance, sign, &
                                    residual, fill, status, limit, peak)
   END SUBROUTINE localizer_dbcsr_pfaffian

! **************************************************************************************************
!> \brief Factor a validated real skew lower triangle and verify the solve independently.
!> \param order Even matrix dimension
!> \param rows Distributed strictly lower COO rows
!> \param cols Distributed strictly lower COO columns
!> \param values Real skew matrix entries
!> \param para_env Communicator
!> \param tolerance Structure, pivot and relative solve tolerance
!> \param sign Pfaffian sign, zero if unresolved or rejected
!> \param residual Largest independent solve relative residual
!> \param fill Stored factor scalar entries over all ranks
!> \param status 0 success, 1 unresolved, -1 input, -4 numerical failure, -6 memory limit
!> \param limit Per-rank numerical matrix/panel/work bytes, excluding COO and metadata
!> \param peak Peak accepted numerical buffer bytes
! **************************************************************************************************
   SUBROUTINE localizer_lower_pfaffian(order, rows, cols, values, para_env, tolerance, sign, residual, &
                                       fill, status, limit, peak)
      INTEGER, INTENT(IN)                                :: order, rows(:), cols(:)
      REAL(dp), INTENT(IN)                               :: values(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: sign
      REAL(dp), INTENT(OUT)                              :: residual
      INTEGER(int_8), INTENT(OUT)                        :: fill
      INTEGER, INTENT(OUT)                               :: status
      INTEGER(int_8), INTENT(IN)                         :: limit
      INTEGER(int_8), INTENT(INOUT)                      :: peak

      INTEGER                                            :: i, j, negative, pf
      REAL(dp)                                           :: rhs_norm
      REAL(dp), ALLOCATABLE                              :: probes(:, :), rhs(:, :)
      TYPE(localizer_factor_type)                        :: factor

      sign = 0
      residual = 0.0_dp
      CALL localizer_factorize(order, rows, cols, values, para_env, factor, negative, status, &
                               retain=.TRUE., skew=.TRUE., tolerance=tolerance, pf_sign=pf, max_memory_bytes=limit)
      fill = factor%entries
      peak = MAX(peak, factor%peak_memory_bytes)
      IF (status == 0) THEN
         ! Include RHS, independent probes, solve update, and pivot workspace before allocation.
         CALL reserve_buffers(factor%retained_entries + 12_int_8*order + 8, factor, para_env, status)
         IF (status == 0) THEN
            ALLOCATE (rhs(order, 4), probes(order, 4))
            DO j = 1, 4
               DO i = 1, order
                  probes(i, j) = SIN(REAL(17*i + 13*j, dp)) + COS(REAL(11*i - 7*j, dp))
               END DO
            END DO
            rhs(:, :) = probes
            CALL localizer_factor_solve(factor, rhs, para_env, status)
            IF (status == 0) THEN
               DO j = 1, 4
                  rhs_norm = SQRT(SUM(probes(:, j)**2))
                  probes(:, j) = 0.0_dp
                  DO i = 1, SIZE(values)
                     probes(rows(i), j) = probes(rows(i), j) + values(i)*rhs(cols(i), j)
                     probes(cols(i), j) = probes(cols(i), j) - values(i)*rhs(rows(i), j)
                  END DO
                  CALL para_env%sum(probes(:, j))
                  DO i = 1, order
                     probes(i, j) = probes(i, j) - SIN(REAL(17*i + 13*j, dp)) - COS(REAL(11*i - 7*j, dp))
                  END DO
                  residual = MAX(residual, SQRT(SUM(probes(:, j)**2))/rhs_norm)
               END DO
               IF (ieee_is_finite(residual) .AND. residual <= tolerance) THEN
                  sign = pf
               ELSE
                  status = 1
               END IF
            END IF
         END IF
      END IF
      peak = MAX(peak, factor%peak_memory_bytes)
      CALL para_env%max(peak)
      CALL localizer_factor_release(factor)
   END SUBROUTINE localizer_lower_pfaffian

! **************************************************************************************************
!> \brief Collect at most two pivot columns, not the global matrix.
!> \param matrix Distributed Schur complement
!> \param pivots Scalar column indices
!> \param para_env Communicator
!> \param columns Replicated pivot columns
! **************************************************************************************************
   SUBROUTINE get_columns(matrix, pivots, para_env, columns)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, INTENT(IN)                                :: pivots(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), INTENT(OUT)                              :: columns(:, :)

      INTEGER                                            :: col, first, j, k, last, row
      LOGICAL                                            :: found
      REAL(dp), POINTER                                  :: block(:, :)

      ! import_matrix assigns cyclic block rows and keeps their columns together.
      columns = 0.0_dp
      DO k = 1, SIZE(pivots)
         col = (pivots(k) - 1)/tile_size + 1
         j = MOD(pivots(k) - 1, tile_size) + 1
         DO row = para_env%mepos + 1, (SIZE(columns, 1) - 1)/tile_size + 1, para_env%num_pe
            CALL dbcsr_get_block_p(matrix, row, col, block, found=found)
            IF (.NOT. found) CYCLE
            first = (row - 1)*tile_size + 1
            last = first + SIZE(block, 1) - 1
            columns(first:last, k) = block(:, j)
         END DO
      END DO
      CALL para_env%sum(columns)
   END SUBROUTINE get_columns

! **************************************************************************************************
!> \brief Repeated solves with distributed LDL panels and replicated right hand sides.
!> \param factor Valid retained factors
!> \param rhs Right hand sides, replaced by solutions
!> \param para_env Communicator
!> \param status 0 success, -4 invalid factors or nonfinite solution
! **************************************************************************************************
   SUBROUTINE localizer_factor_solve(factor, rhs, para_env, status)
      TYPE(localizer_factor_type), INTENT(IN)            :: factor
      REAL(dp), INTENT(INOUT)                            :: rhs(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: i, invalid, j, k, row, width
      REAL(dp), ALLOCATABLE                              :: pivot_rhs(:, :)

      status = -4
      invalid = 0
      IF (.NOT. factor%valid .OR. SIZE(rhs, 1) /= factor%order .OR. SIZE(rhs, 2) < 1) invalid = 1
      IF (.NOT. ALL(ieee_is_finite(rhs))) invalid = 1
      CALL para_env%max(invalid)
      IF (invalid /= 0) RETURN
      invalid = MERGE(1, 0, factor%retained_entries + &
                      2_int_8*SIZE(rhs, 2)*(INT(factor%order, int_8) + 1) > factor%memory_limit/8_int_8)
      CALL para_env%max(invalid)
      IF (invalid /= 0) THEN
         status = -6
         RETURN
      END IF
      rhs = rhs/factor%scale
      IF (ALLOCATED(factor%panels(1)%ipiv)) THEN
         CALL solve_block_ldl(factor, rhs, para_env, status)
         RETURN
      END IF
      ALLOCATE (pivot_rhs(2, SIZE(rhs, 2)))
      DO k = 1, factor%steps
         width = factor%panels(k)%width
         ! Row owners keep the evolving RHS. Replicate a row only when it becomes a pivot.
         pivot_rhs = 0.0_dp
         DO j = 1, width
            row = factor%panels(k)%pivot(j)
            IF (MOD((row - 1)/tile_size, para_env%num_pe) == para_env%mepos) pivot_rhs(j, :) = rhs(row, :)
         END DO
         CALL para_env%sum(pivot_rhs)
         rhs(factor%panels(k)%pivot(:width), :) = pivot_rhs(:width, :)
         DO i = 1, SIZE(factor%panels(k)%rows)
            row = factor%panels(k)%rows(i)
            DO j = 1, width
               rhs(row, :) = rhs(row, :) - factor%panels(k)%values(i, j)*pivot_rhs(j, :)
            END DO
         END DO
      END DO
      DO k = 1, factor%steps
         width = factor%panels(k)%width
         pivot_rhs(:width, :) = MATMUL(factor%panels(k)%inverse(:width, :width), rhs(factor%panels(k)%pivot(:width), :))
         rhs(factor%panels(k)%pivot(:width), :) = pivot_rhs(:width, :)
      END DO
      DO k = factor%steps, 1, -1
         width = factor%panels(k)%width
         pivot_rhs = 0.0_dp
         DO i = 1, SIZE(factor%panels(k)%rows)
            row = factor%panels(k)%rows(i)
            DO j = 1, width
               pivot_rhs(j, :) = pivot_rhs(j, :) + factor%panels(k)%values(i, j)*rhs(row, :)
            END DO
         END DO
         CALL para_env%sum(pivot_rhs)
         rhs(factor%panels(k)%pivot(:width), :) = rhs(factor%panels(k)%pivot(:width), :) - pivot_rhs(:width, :)
      END DO
      invalid = 0
      IF (.NOT. ALL(ieee_is_finite(rhs))) invalid = 1
      CALL para_env%max(invalid)
      IF (invalid /= 0) RETURN
      status = 0
   END SUBROUTINE localizer_factor_solve

! **************************************************************************************************
!> \brief Release elimination panels, including a partially failed factorization.
!> \param factor Factor context
! **************************************************************************************************
   SUBROUTINE localizer_factor_release(factor)
      TYPE(localizer_factor_type), INTENT(INOUT)         :: factor

      IF (ALLOCATED(factor%panels)) DEALLOCATE (factor%panels)
      factor%order = 0
      factor%steps = 0
      factor%scale = 0.0_dp
      factor%peak_memory_mb = 0.0_dp
      factor%entries = 0
      factor%workspace_entries = 0
      factor%peak_memory_bytes = 0
      factor%retained_entries = 0
      factor%memory_limit = HUGE(0_int_8)
      factor%valid = .FALSE.
   END SUBROUTINE localizer_factor_release

END MODULE localizer_dbcsr_factor

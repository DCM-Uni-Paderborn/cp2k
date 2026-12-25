!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
PROGRAM kpsym_unittest
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE cryssym,                         ONLY: &
        crys_sym_cartesian_halfturn, crys_sym_gen, crys_sym_grid_compatible, crys_sym_grid_type, &
        crys_sym_lattice_rotations, csym_type, kpoint_gen, kpoint_gen_general, release_csym_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_create,&
                                              kpoint_star_density,&
                                              kpoint_star_operator,&
                                              kpoint_star_operator_defect,&
                                              kpoint_star_orbitals,&
                                              kpoint_star_symmetrize_guess
   USE kpoint_mo_symmetry_methods,      ONLY: kpoint_cell_gauge_action,&
                                              kpoint_halfturn_symmetry
   USE kpoint_types,                    ONLY: kpoint_star_type,&
                                              kpoint_sym_create,&
                                              kpoint_sym_type,&
                                              kpoint_type
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE physcon,                         ONLY: bohr
   USE qs_kpoint_density_state,         ONLY: kpoint_density_metric_transport
   USE spglib_f08,                      ONLY: spg_get_major_version

   IMPLICIT NONE
   REAL(dp), PARAMETER :: ice_ix(3, 36) = RESHAPE([ &
                                                  -0.006830_dp, 0.340009_dp, 0.190161_dp, &
                                                  0.113981_dp, 0.164412_dp, 0.283330_dp, &
                                                  0.309270_dp, 0.370346_dp, 0.106284_dp, &
                                                  0.159991_dp, 0.493170_dp, 0.440161_dp, &
                                                  0.335588_dp, 0.613981_dp, 0.533330_dp, &
                                                  0.129654_dp, 0.809270_dp, 0.356284_dp, &
                                                  0.840009_dp, 0.506830_dp, -0.059839_dp, &
                                                  0.664412_dp, 0.386019_dp, 0.033330_dp, &
                                                  0.870346_dp, 0.190730_dp, 0.856284_dp, &
                                                  0.506830_dp, 0.840009_dp, 1.059839_dp, &
                                                  0.386019_dp, 0.664412_dp, 0.966670_dp, &
                                                  0.190730_dp, 0.870346_dp, 0.143716_dp, &
                                                  0.493170_dp, 0.159991_dp, 0.559839_dp, &
                                                  0.613981_dp, 0.335588_dp, 0.466670_dp, &
                                                  0.809270_dp, 0.129654_dp, 0.643716_dp, &
                                                  0.370346_dp, 0.309270_dp, -0.106284_dp, &
                                                  0.659991_dp, 1.006830_dp, 0.309839_dp, &
                                                  0.835588_dp, 0.886019_dp, 0.216670_dp, &
                                                  0.629654_dp, 0.690730_dp, 0.393716_dp, &
                                                  1.006830_dp, 0.659991_dp, 0.690161_dp, &
                                                  0.886019_dp, 0.835588_dp, 0.783330_dp, &
                                                  0.690730_dp, 0.629654_dp, 0.606284_dp, &
                                                  0.340009_dp, -0.006830_dp, 0.809839_dp, &
                                                  0.164412_dp, 0.113981_dp, 0.716670_dp, &
                                                  0.114088_dp, 0.310030_dp, 0.267366_dp, &
                                                  0.189970_dp, 0.614088_dp, 0.517366_dp, &
                                                  0.810030_dp, 0.385912_dp, 0.017365_dp, &
                                                  0.385912_dp, 0.810030_dp, 0.982634_dp, &
                                                  0.614088_dp, 0.189970_dp, 0.482634_dp, &
                                                  0.689970_dp, 0.885912_dp, 0.232634_dp, &
                                                  0.885912_dp, 0.689970_dp, 0.767366_dp, &
                                                  0.310030_dp, 0.114088_dp, 0.732634_dp, &
                                                  0.404256_dp, 0.404256_dp, 0.000000_dp, &
                                                  0.095744_dp, 0.904256_dp, 0.250000_dp, &
                                                  0.904256_dp, 0.095744_dp, 0.750000_dp, &
                                                  0.595744_dp, 0.595744_dp, 0.500000_dp], [3, 36])
   REAL(dp) :: cell(3, 3), coords(3, 36), halfturn_cell(3, 3), ne_coords(3, 2), shifted(3, 36)
   REAL(dp), ALLOCATABLE :: angular_rotations(:, :, :)
   INTEGER :: i, io_unit
   INTEGER :: types(36)

   CALL cp2k_init()
   CALL check_star_adjoint()
   CALL check_grid_operations()
   CALL check_metric_transport()
   io_unit = cp_logger_get_default_io_unit()
   cell = 0.0_dp
   cell(1, 1) = 6.784903_dp*bohr
   cell(2, 2) = 6.784903_dp*bohr
   cell(3, 3) = 6.807916_dp*bohr
   types(:24) = 1
   types(25:) = 2
   coords = ice_ix

   ! Rounded coordinates put seven operations within a few ulps of the boundary.
   CALL check_mesh(coords, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   CALL check_mesh(coords, cell, 1.0e-6_dp, 6, .FALSE., .TRUE., proper_rotations_only=.TRUE.)
   CALL check_mesh(coords, cell, 1.0e-7_dp, 14, .FALSE., .TRUE.)
   ! FULL_GRID overrides both atomic symmetry and time-reversal reduction.
   CALL check_mesh(coords, cell, 1.0e-6_dp, 27, .FALSE., .FALSE., full_grid=.TRUE., proper_rotations_only=.TRUE.)
   shifted = coords + SPREAD([0.137_dp, -0.231_dp, 0.319_dp], 2, 36)
   CALL check_mesh(shifted, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   CALL check_mesh(coords, 1.3_dp*cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   DO i = 1, 24
      shifted(:, i) = coords(:, 25 - i)
   END DO
   DO i = 25, 36
      shifted(:, i) = coords(:, 61 - i)
   END DO
   CALL check_mesh(shifted, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)

   ! Restrict the complete orthorhombic group without adding little-group weights.
   halfturn_cell = 0.0_dp
   halfturn_cell(1, 1) = 7.0_dp
   halfturn_cell(2, 2) = 6.4_dp
   halfturn_cell(3, 3) = 6.7_dp
   CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                   1.e-8_dp, 8, .FALSE., .TRUE., cartesian_half_turns=.TRUE.)
   IF (spg_get_major_version() > 0) THEN
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., cartesian_half_turns=.TRUE., &
                      use_spglib_reduction=.TRUE.)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., cartesian_half_turns=.TRUE., &
                      use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE.)
   END IF

   ! Proper cubic rotations retain quarter-turns while excluding reflections.
   halfturn_cell = 0.0_dp
   DO i = 1, 3
      halfturn_cell(i, i) = 7.0_dp
   END DO
   CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                   1.e-8_dp, 4, .FALSE., .TRUE., proper_rotations_only=.TRUE., expected_operations=24)
   IF (spg_get_major_version() > 0) THEN
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                      1.e-8_dp, 4, .FALSE., .TRUE., proper_rotations_only=.TRUE., expected_operations=24, &
                      use_spglib_reduction=.TRUE.)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                      1.e-8_dp, 4, .FALSE., .TRUE., proper_rotations_only=.TRUE., expected_operations=24, &
                      use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE.)
   END IF

   ! The restricted cubic group must also reduce to four Cartesian half-turns.
   DO i = 0, MERGE(2, 0, spg_get_major_version() > 0)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), halfturn_cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., cartesian_half_turns=.TRUE., &
                      use_spglib_reduction=i > 0, use_spglib_backend=i == 2, expected_operations=4)
   END DO

   ! A displaced mirror plane can preserve the atoms while failing to permute the grid.
   cell = 0.0_dp
   DO i = 1, 3
      cell(i, i) = 12.0_dp
   END DO
   ne_coords = RESHAPE([1.5_dp, 0.5_dp, 1.0_dp/3.0_dp, 0.5_dp, 0.5_dp, 2.0_dp/3.0_dp], [3, 2])
   CALL check_mesh(ne_coords, cell, 1.e-8_dp, 6, .FALSE., .TRUE., &
                   integration_grids=[crys_sym_grid_type([25, 25, 25], .FALSE.)], expected_operations=16)
   ne_coords(3, :) = ne_coords(3, :) - 2.e-4_dp*[0.13_dp, -0.07_dp]/12.0_dp
   CALL check_mesh(ne_coords, cell, 1.e-8_dp, 6, .FALSE., .TRUE., &
                   integration_grids=[crys_sym_grid_type([25, 25, 25], .FALSE.)], expected_operations=8)
   ! A rounded backend translation must not turn an approximate atom map into exact grid symmetry.
   CALL check_mesh(ne_coords, cell, 1.e-6_dp, 6, .FALSE., .TRUE., &
                   integration_grids=[crys_sym_grid_type([25, 25, 25], .FALSE.)], expected_operations=8)
   IF (spg_get_major_version() > 0) THEN
      CALL check_mesh(ne_coords, cell, 1.e-6_dp, 6, .FALSE., .TRUE., &
                      integration_grids=[crys_sym_grid_type([25, 25, 25], .FALSE.)], expected_operations=8, &
                      use_spglib_reduction=.TRUE.)
      CALL check_mesh(ne_coords, cell, 1.e-6_dp, 6, .FALSE., .TRUE., &
                      integration_grids=[crys_sym_grid_type([25, 25, 25], .FALSE.)], expected_operations=8, &
                      use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE.)
   END IF

   ! A hexagonal rotation can permute the real points and send frequencies outside the box.
   IF (spg_get_major_version() > 0) THEN
      cell = 0.0_dp
      cell(1, 1:2) = [10.0_dp, 5.0_dp]
      cell(2, 2) = 5.0_dp*SQRT(3.0_dp)
      cell(3, 3) = 20.0_dp
      CALL crys_sym_lattice_rotations(cell, angular_rotations)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, &
                      1.e-8_dp, 6, .FALSE., .TRUE., use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE., &
                      integration_grids=[crys_sym_grid_type([20, 20, 40], .TRUE.)], expected_operations=24, &
                      angular_rotations=angular_rotations)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE., &
                      integration_grids=[crys_sym_grid_type([20, 20, 40], .TRUE., .TRUE.)], expected_operations=8, &
                      angular_rotations=angular_rotations)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE., &
                      integration_grids=[crys_sym_grid_type([20, 20, 40], .FALSE.)], expected_operations=8, &
                      angular_rotations=angular_rotations)
      ! A previously defined orthorhombic angular grid does not acquire the new sixfold symmetry.
      halfturn_cell = cell
      halfturn_cell(1, 2) = 0.0_dp
      CALL crys_sym_lattice_rotations(halfturn_cell, angular_rotations)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, &
                      1.e-8_dp, 8, .FALSE., .TRUE., use_spglib_reduction=.TRUE., use_spglib_backend=.TRUE., &
                      integration_grids=[crys_sym_grid_type([20, 20, 40], .TRUE.)], expected_operations=8, &
                      angular_rotations=angular_rotations)
      DEALLOCATE (angular_rotations)
   END IF

   ! Genuine tolerance-induced nonclosure must still trigger the orbit guard.
   cell = 0.0_dp
   cell(1, 1) = 6.784903_dp*bohr
   cell(2, 2) = 6.784903_dp*bohr
   cell(3, 3) = 6.807916_dp*bohr
   coords = ice_ix
   coords(3, 27) = coords(3, 27) + 1.0e-6_dp
   coords(3, 33) = coords(3, 33) + 0.75e-6_dp
   coords(3, 36) = coords(3, 36) - 0.75e-6_dp
   CALL check_mesh(coords, cell, 1.0e-6_dp, 14, .TRUE., .FALSE.)
   IF (io_unit > 0) WRITE (io_unit, *) "K290 tolerance-boundary and orbit-guard tests passed"
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Restart transport must preserve a common spatial action and nonorthogonal AO gauges.
! **************************************************************************************************
   SUBROUTINE check_metric_transport()
      COMPLEX(dp) :: basis(2, 2), current(2, 2), expected(2, 2), inverse(2, 2), previous(2, 2), &
         rotation(2, 2), scaled_current(2, 2), scaled_previous(2, 2)
      COMPLEX(dp), ALLOCATABLE                           :: transport(:, :)
      INTEGER                                            :: info

      previous = CMPLX(RESHAPE([2.0_dp, 0.4_dp, 0.4_dp, 2.0_dp], [2, 2]), 0.0_dp, dp)
      current = CMPLX(RESHAPE([1.4_dp, 0.6_dp, 0.6_dp, 1.4_dp], [2, 2]), 0.0_dp, dp)
      rotation = CMPLX(RESHAPE([0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp], [2, 2]), 0.0_dp, dp)
      expected(1, 1) = 0.5_dp*(SQRT(1.2_dp) + SQRT(2.0_dp))
      expected(1, 2) = 0.5_dp*(SQRT(1.2_dp) - SQRT(2.0_dp))
      expected(2, 1) = expected(1, 2)
      expected(2, 2) = expected(1, 1)
      CALL kpoint_density_metric_transport(previous, current, transport, info)
      IF (info /= 0) ERROR STOP 'Positive restart metric pair rejected'
      IF (MAXVAL(ABS(transport - expected)) > 1.e-12_dp) ERROR STOP 'Incorrect relative metric square root'
      IF (MAXVAL(ABS(MATMUL(CONJG(TRANSPOSE(transport)), MATMUL(current, transport)) - previous)) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport changed the charge metric'
      END IF
      IF (MAXVAL(ABS(MATMUL(transport, rotation) - MATMUL(rotation, transport))) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport broke a common spatial symmetry'
      END IF
      ! A complex nonunitary AO change makes both the relative root and spatial action non-Hermitian.
      basis = CMPLX(0.0_dp, 0.0_dp, dp)
      basis(1, 1) = 1.2_dp
      basis(2, 2) = 0.7_dp
      basis(1, 2) = CMPLX(0.0_dp, 0.2_dp, dp)
      inverse = CMPLX(0.0_dp, 0.0_dp, dp)
      inverse(1, 1) = 1.0_dp/1.2_dp
      inverse(2, 2) = 1.0_dp/0.7_dp
      inverse(1, 2) = -basis(1, 2)/(1.2_dp*0.7_dp)
      scaled_previous = MATMUL(CONJG(TRANSPOSE(basis)), MATMUL(previous, basis))
      scaled_current = MATMUL(CONJG(TRANSPOSE(basis)), MATMUL(current, basis))
      CALL kpoint_density_metric_transport(scaled_previous, scaled_current, transport, info)
      IF (info /= 0) ERROR STOP 'Nonorthogonal AO metric pair rejected'
      IF (MAXVAL(ABS(transport - MATMUL(inverse, MATMUL(expected, basis)))) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport depends on the AO coordinate frame'
      END IF
      CALL kpoint_density_metric_transport(previous, previous, transport, info)
      IF (info /= 0) ERROR STOP 'Unchanged restart metric rejected'
      transport(1, 1) = transport(1, 1) - 1.0_dp
      transport(2, 2) = transport(2, 2) - 1.0_dp
      IF (MAXVAL(ABS(transport)) > 1.e-12_dp) ERROR STOP 'Unchanged metric moved the restart state'
      previous(1, 1) = -1.0_dp
      CALL kpoint_density_metric_transport(previous, current, transport, info)
      IF (info == 0) ERROR STOP 'Nonpositive restart metric accepted'
   END SUBROUTINE check_metric_transport

! **************************************************************************************************
!> \brief Require all quadratures to admit a spatial operation.
! **************************************************************************************************
   SUBROUTINE check_grid_operations()
      INTEGER                                            :: axis
      REAL(dp)                                           :: rotation(3, 3), translation(3)

      rotation = 0.0_dp
      DO axis = 1, 3
         rotation(axis, axis) = 1.0_dp
      END DO
      translation = [0.5_dp, 0.0_dp, 0.0_dp]
      IF (.NOT. crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Grid-compatible fractional translation rejected'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([3, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Grid-incompatible fractional translation retained'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 4], .FALSE.), &
                                                           crys_sym_grid_type([3, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Incompatible secondary integration grid ignored'
      END IF
      translation = [1.0_dp, -2.0_dp, 3.0_dp]
      rotation(1, 1) = 0.0_dp
      rotation(2, 2) = 0.0_dp
      rotation(1, 2) = 1.0_dp
      rotation(2, 1) = 1.0_dp
      IF (.NOT. crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 6], .FALSE.)])) THEN
         ERROR STOP 'Grid-compatible axis exchange rejected'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 6, 6], .FALSE.)])) THEN
         ERROR STOP 'Grid-incompatible axis exchange retained'
      END IF
   END SUBROUTINE check_grid_operations

! **************************************************************************************************
!> \brief Check native symmetry phases, nonorthogonal AO rotations and the weighted trace adjoint.
!>        Include atom permutation, time reversal, unequal and zero representative weights,
!>        unused little-group metadata, and independence from legacy SCF phase calibration.
! **************************************************************************************************
   SUBROUTINE check_star_adjoint()
      COMPLEX(dp) :: action(6, 6), base(6, 6), coefficients(6, 2, 2), covariant(6, 6, 4), &
         density(6, 6, 2), expected(6, 2), inverse(6, 6), operators(6, 6, 4), reference(6, 6, 2)
      COMPLEX(dp), ALLOCATABLE                           :: expanded(:, :, :), orbitals(:, :, :), &
                                                            reduced(:, :, :), selected(:, :, :)
      INTEGER                                            :: i, ik, j, link, pass, status
      LOGICAL                                            :: antiunitary
      REAL(dp)                                           :: defect, lhs, metric_scale(6), rhs, &
                                                            rotation(3, 3), scale
      TYPE(kpoint_star_type)                             :: map
      TYPE(kpoint_sym_type), POINTER                     :: sym
      TYPE(kpoint_type), POINTER                         :: kpoint

      ALLOCATE (kpoint)
      kpoint%nkp = 2
      ALLOCATE (kpoint%xkp(3, 2), kpoint%wkp(2), kpoint%kp_sym(2), kpoint%atype(2), &
                kpoint%ibrot(2), kpoint%kind_rotmat(2, 1))
      kpoint%xkp(:, 1) = [0.13_dp, 0.21_dp, 0.07_dp]
      kpoint%xkp(:, 2) = [0.31_dp, 0.17_dp, 0.11_dp]
      kpoint%atype = 1
      kpoint%ibrot = [1, 2]
      DO i = 1, 2
         ALLOCATE (kpoint%kind_rotmat(i, 1)%rmat(3, 3))
         CALL kpoint_sym_create(kpoint%kp_sym(i)%kpoint_sym)
      END DO
      kpoint%kind_rotmat(1, 1)%rmat = 0.0_dp
      DO i = 1, 3
         kpoint%kind_rotmat(1, 1)%rmat(i, i) = 1.0_dp
      END DO
      ! A Cartesian rotation has a nonorthogonal representation in a scaled AO basis.
      kpoint%kind_rotmat(2, 1)%rmat = RESHAPE([0.0_dp, 0.5_dp, 0.0_dp, &
                                               -2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      sym => kpoint%kp_sym(1)%kpoint_sym
      sym%apply_symmetry = .TRUE.
      sym%nwght = 3
      sym%nwred = 4
      ALLOCATE (sym%rot(3, 3, 4), sym%rotp(4), sym%f0(2, 4), sym%fcell(3, 2, 4), sym%fcell_gauge(3, 2, 4), &
                sym%phase_mode(4), sym%xkp(3, 4))
      DO i = 1, 4
         sym%rot(:, :, i) = kpoint%kind_rotmat(1, 1)%rmat
         sym%f0(:, i) = [1, 2]
         sym%xkp(:, i) = kpoint%xkp(:, 1)
      END DO
      sym%rot(:, :, 2) = RESHAPE([0.0_dp, 1.0_dp, 0.0_dp, &
                                  -1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      sym%rot(:, :, 3) = sym%rot(:, :, 2)
      sym%rotp = [1, 2, -2, 1]
      sym%f0(:, 2) = [2, 1]
      sym%f0(:, 3) = [2, 1]
      sym%fcell_gauge = 0
      sym%fcell_gauge(:, 1, 2) = [1, 0, 0]
      sym%fcell_gauge(:, 2, 2) = [0, -1, 1]
      sym%fcell_gauge(:, :, 3) = sym%fcell_gauge(:, :, 2)
      ! Move the first atom by one x lattice vector while retaining its folded center.
      sym%fcell = sym%fcell_gauge
      sym%fcell(:, 1, 2) = sym%fcell(:, 1, 2) + [0, 1, 0]
      sym%fcell(:, 2, 2) = sym%fcell(:, 2, 2) - [1, 0, 0]
      sym%fcell(:, :, 3) = sym%fcell(:, :, 2)
      sym%phase_mode = [1, 1, 2, 1]
      sym%xkp(:, 2) = [-0.21_dp, 0.13_dp, 0.07_dp]
      sym%xkp(:, 3) = -sym%xkp(:, 2)
      DO ik = 1, 2
         DO j = 1, 2
            DO i = 1, 6
               coefficients(i, j, ik) = CMPLX(SIN(0.17_dp*REAL(i + 2*j + 3*ik, dp)), &
                                              COS(0.23_dp*REAL(2*i - j + 4*ik, dp)), dp)
            END DO
         END DO
         density(:, :, ik) = MATMUL(coefficients(:, :, ik), CONJG(TRANSPOSE(coefficients(:, :, ik))))
      END DO
      DO link = 1, 4
         DO j = 1, 6
            DO i = 1, 6
               operators(i, j, link) = CMPLX(SIN(0.19_dp*REAL(i + 2*j + link, dp)), &
                                             COS(0.29_dp*REAL(2*i - j + 3*link, dp)), dp)
            END DO
         END DO
         operators(:, :, link) = 0.5_dp*(operators(:, :, link) + CONJG(TRANSPOSE(operators(:, :, link))))
      END DO
      DO pass = 1, 4
         kpoint%wkp = [0.37_dp, 0.63_dp]
         sym%phase_mode = 0
         IF (MOD(pass, 2) == 0) kpoint%wkp = [0.0_dp, 1.0_dp]
         IF (MOD(pass, 2) == 0) sym%phase_mode = [1, 2, 1, 2]
         CALL kpoint_star_create(kpoint, [3, 3], map, original_atom_positions=pass > 2)
         IF (SIZE(map%weights) /= 4 .OR. ANY(map%representative /= [1, 1, 1, 2])) THEN
            ERROR STOP 'Little-group metadata added spurious density contributions'
         END IF
         CALL kpoint_star_density(map, density, expanded)
         CALL kpoint_star_orbitals(map, coefficients, orbitals)
         DO link = 1, 4
            ik = map%representative(link)
            CALL kpoint_cell_gauge_action(kpoint, ik, map%operation(link), map%vectors(:, link), &
                                          action, rotation, antiunitary, status, &
                                          original_atom_positions=map%original_atom_positions)
            IF (status /= 0) ERROR STOP 'The independent cell-gauge AO action is unavailable'
            IF (antiunitary) THEN
               expected = MATMUL(action, CONJG(coefficients(:, :, ik)))
            ELSE
               expected = MATMUL(action, coefficients(:, :, ik))
            END IF
            IF (.NOT. MAXVAL(ABS(orbitals(:, :, link) - expected)) <= 1.e-13_dp) THEN
               ERROR STOP 'Orbital symmetry changed an atom permutation, AO rotation or Bloch phase'
            END IF
            IF (.NOT. MAXVAL(ABS(expanded(:, :, link) - MATMUL(expected, CONJG(TRANSPOSE(expected))))) <= 1.e-12_dp) THEN
               ERROR STOP 'Native density symmetry differs from transformed orbital factors'
            END IF
         END DO
         ! Independently construct covariant operators using the scaled AO metric.
         metric_scale = [.25_dp, 1._dp, 1._dp, .25_dp, 1._dp, 1._dp]
         DO link = 1, SIZE(map%weights)
            ik = map%representative(link)
            CALL kpoint_cell_gauge_action(kpoint, ik, map%operation(link), map%vectors(:, link), &
                                          action, rotation, antiunitary, status, &
                                          original_atom_positions=map%original_atom_positions)
            IF (status /= 0) ERROR STOP 'Covariance control has no independent AO action'
            DO j = 1, 6
               DO i = 1, 6
                  inverse(i, j) = CONJG(action(j, i))*metric_scale(j)/metric_scale(i)
               END DO
            END DO
            base = density(:, :, ik)
            IF (antiunitary) base = CONJG(base)
            covariant(:, :, link) = MATMUL(CONJG(TRANSPOSE(inverse)), MATMUL(base, inverse))
         END DO
         CALL kpoint_star_operator_defect(map, covariant, defect, scale)
         IF (defect > 1.e-12_dp*MAX(1._dp, scale)) ERROR STOP 'Covariant physical operators failed the star check'
         covariant(1, 1, 2) = covariant(1, 1, 2) + .1_dp
         CALL kpoint_star_operator_defect(map, covariant, defect, scale)
         IF (defect < 1.e-4_dp) ERROR STOP 'Broken operator covariance was hidden by star averaging'
         CALL kpoint_star_operator(map, operators, reduced)
         DO ik = 1, 2
            CALL kpoint_star_operator(map, operators, selected, representative=ik)
            IF (SIZE(selected, 3) /= 1) ERROR STOP 'A selected operator has more than one representative'
            IF (.NOT. MAXVAL(ABS(selected(:, :, 1) - reduced(:, :, ik))) <= 1.e-13_dp) THEN
               ERROR STOP 'A selected operator differs from the full irreducible adjoint'
            END IF
         END DO
         lhs = 0.0_dp
         rhs = 0.0_dp
         DO link = 1, 4
            lhs = lhs + map%weights(link)*REAL(SUM(CONJG(operators(:, :, link))*expanded(:, :, link)), dp)
         END DO
         DO ik = 1, 2
            rhs = rhs + kpoint%wkp(ik)*REAL(SUM(CONJG(reduced(:, :, ik))*density(:, :, ik)), dp)
         END DO
         IF (.NOT. ABS(lhs - rhs) <= 1.e-12_dp*MAX(1.0_dp, ABS(lhs), ABS(rhs))) THEN
            ERROR STOP 'Weighted k-point symmetry is not paired with its operator adjoint'
         END IF
         IF (MOD(pass, 2) == 1) reference = reduced
         IF (MOD(pass, 2) == 0) THEN
            IF (.NOT. MAXVAL(ABS(reduced - reference)) <= 1.e-13_dp) THEN
               ERROR STOP 'Zero representative weight changed an unweighted symmetry operator'
            END IF
         END IF
      END DO
      ! The fourth operation fixes k modulo a reciprocal lattice vector and conjugates H.
      ! The two other arms of the star do not belong to this average.
      sym%rotp(4) = -1
      sym%xkp(1, 4) = kpoint%xkp(1, 1) + 1.0_dp
      CALL kpoint_star_symmetrize_guess(map, 1, reduced(:, :, 1))
      IF (MAXVAL(ABS(reduced(:, :, 1) - REAL(reference(:, :, 1), dp))) > 1.e-12_dp) THEN
         ERROR STOP 'The initial Hamiltonian does not respect the little group'
      END IF
      CALL check_auxiliary_star(kpoint, .FALSE.)
      CALL check_auxiliary_star(kpoint, .FALSE., original_atom_positions=.TRUE.)
      ! A fixed-point operation is usable independently of Brillouin-zone reduction.
      sym%apply_symmetry = .FALSE.
      sym%nwght = 1
      IF (kpoint_halfturn_symmetry(kpoint)) ERROR STOP 'Non-half-turn little-group operation accepted'
      sym%nwred = 1
      IF (.NOT. kpoint_halfturn_symmetry(kpoint)) ERROR STOP 'Identity spatial group rejected'
      sym%nwred = 4
      kpoint%xkp(:, 1) = 0.0_dp
      kpoint%wkp = [0.37_dp, 0.63_dp]
      sym%xkp = 0.0_dp
      CALL kpoint_cell_gauge_action(kpoint, 1, 2, kpoint%xkp(:, 1), action, rotation, antiunitary, status)
      IF (status /= 0 .OR. antiunitary) ERROR STOP 'Fixed-point AO action is unavailable'
      IF (MAXVAL(ABS(action(1:3, 4:6) - kpoint%kind_rotmat(2, 1)%rmat)) > 1.e-13_dp .OR. &
          MAXVAL(ABS(action(4:6, 1:3) - kpoint%kind_rotmat(2, 1)%rmat)) > 1.e-13_dp) THEN
         ERROR STOP 'Fixed-point AO action changed the native rotation or atom map'
      END IF
      CALL kpoint_star_create(kpoint, [3, 3], map)
      IF (SIZE(map%weights) /= 2) ERROR STOP 'Fixed-point operations added mesh contributions'
      IF (ANY(map%weights /= kpoint%wkp)) ERROR STOP 'Fixed-point operations changed mesh weights'
      CALL kpoint_star_density(map, density, expanded)
      IF (MAXVAL(ABS(expanded - density)) > 1.e-12_dp) THEN
         ERROR STOP 'Storing fixed-point operations changed the selected star density'
      END IF
      ! A complete reflection/conjugation group at Gamma adds no mesh points.
      kpoint%kind_rotmat(2, 1)%rmat(1, 2) = 2.0_dp
      sym%rot(:, :, 2) = RESHAPE([0.0_dp, 1.0_dp, 0.0_dp, &
                                  1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      sym%rot(:, :, 3) = sym%rot(:, :, 2)
      sym%rotp(4) = -1
      covariant = 0.0_dp
      DO link = 1, 2
         DO i = 1, 6
            covariant(i, i, link) = metric_scale(i)
         END DO
      END DO
      CALL kpoint_star_operator_defect(map, covariant(:, :, :2), defect, scale, little_group=.TRUE.)
      IF (.NOT. defect <= 1.e-12_dp) ERROR STOP 'A compatible Gamma operator failed its complete-group check'
      covariant(1, 1, 1) = covariant(1, 1, 1) + .1_dp
      CALL kpoint_star_operator_defect(map, covariant(:, :, :2), defect, scale)
      IF (.NOT. defect <= 1.e-12_dp) ERROR STOP 'A fixed-point operation changed the distinct-star comparison'
      CALL kpoint_star_operator_defect(map, covariant(:, :, :2), defect, scale, little_group=.TRUE.)
      IF (.NOT. defect >= 1.e-4_dp) ERROR STOP 'A broken fixed-point operator escaped the complete-group check'
      covariant(1, 1, 1) = metric_scale(1)
      covariant(1, 2, 1) = CMPLX(0.0_dp, .1_dp, dp)
      covariant(2, 1, 1) = CONJG(covariant(1, 2, 1))
      CALL kpoint_star_operator_defect(map, covariant(:, :, :2), defect, scale, little_group=.TRUE.)
      IF (.NOT. defect >= 1.e-4_dp) ERROR STOP 'A broken conjugating fixed-point operator was accepted'
      kpoint%full_grid = .TRUE.
      CALL kpoint_star_operator_defect(map, covariant(:, :, :2), defect, scale, little_group=.TRUE.)
      IF (.NOT. defect <= 1.e-12_dp) ERROR STOP 'The full physical mesh acquired a fixed-point restriction'
      CALL check_auxiliary_star(kpoint, .TRUE.)
      map = kpoint_star_type()
      DEALLOCATE (sym%rot, sym%rotp, sym%f0, sym%fcell, sym%fcell_gauge, sym%phase_mode, sym%xkp)
      DO i = 1, 2
         DEALLOCATE (kpoint%kp_sym(i)%kpoint_sym, kpoint%kind_rotmat(i, 1)%rmat)
         DEALLOCATE (kpoint%kind_rotmat_aux(i, 1)%rmat)
      END DO
      DEALLOCATE (kpoint%xkp, kpoint%wkp, kpoint%kp_sym, kpoint%atype, kpoint%ibrot, &
                  kpoint%kind_rotmat, kpoint%kind_rotmat_aux)
      DEALLOCATE (kpoint)
   END SUBROUTINE check_star_adjoint

! **************************************************************************************************
!> \brief Auxiliary s+p blocks must not use the primary scaled p rotation matrices.
!> \param kpoint Existing two-atom spatial and time-reversal metadata.
!> \param little_group Test fixed-point operator covariance instead of star expansion.
!> \param original_atom_positions Check Bloch fields centered at the original atom images.
! **************************************************************************************************
   SUBROUTINE check_auxiliary_star(kpoint, little_group, original_atom_positions)
      TYPE(kpoint_type), POINTER                         :: kpoint
      LOGICAL, INTENT(IN)                                :: little_group
      LOGICAL, INTENT(IN), OPTIONAL                      :: original_atom_positions

      COMPLEX(dp) :: action(8, 8), coefficients(8, 2, 2), cross(8, 6, 2), &
         cross_operators(8, 6, 4), density(8, 8, 2), expected(8, 2), missing_action(6, 6), &
         operators(8, 8, 4), primary_coefficients(6, 2, 2)
      COMPLEX(dp), ALLOCATABLE                           :: expanded(:, :, :), orbitals(:, :, :), &
                                                            primary_orbitals(:, :, :), &
                                                            reduced(:, :, :)
      INTEGER                                            :: i, ik, j, link, status
      LOGICAL                                            :: antiunitary, full_grid, original
      REAL(dp)                                           :: defect, lhs, rhs, rotation(3, 3), scale, &
                                                            weights(2)
      TYPE(kpoint_star_type)                             :: map, primary_map
      TYPE(kpoint_sym_type), POINTER                     :: sym

      sym => kpoint%kp_sym(1)%kpoint_sym
      original = .FALSE.
      IF (PRESENT(original_atom_positions)) original = original_atom_positions
      IF (.NOT. ASSOCIATED(kpoint%kind_rotmat_aux)) THEN
         CALL kpoint_cell_gauge_action(kpoint, 1, 2, sym%xkp(:, 2), missing_action, &
                                       rotation, antiunitary, status, for_aux_fit=.TRUE.)
         IF (status == 0) ERROR STOP 'Missing auxiliary rotations used primary AO metadata'
         ALLOCATE (kpoint%kind_rotmat_aux(2, 1))
         DO i = 1, 2
            ALLOCATE (kpoint%kind_rotmat_aux(i, 1)%rmat(4, 4))
         END DO
      END IF
      DO i = 1, 2
         kpoint%kind_rotmat_aux(i, 1)%rmat = 0.0_dp
         kpoint%kind_rotmat_aux(i, 1)%rmat(1, 1) = 1.0_dp
         kpoint%kind_rotmat_aux(i, 1)%rmat(2:4, 2:4) = sym%rot(:, :, i)
      END DO
      full_grid = kpoint%full_grid
      weights = kpoint%wkp
      kpoint%full_grid = .FALSE.
      kpoint%wkp = [.37_dp, .63_dp]
      CALL kpoint_star_create(kpoint, [4, 4], map, for_aux_fit=.TRUE., original_atom_positions=original)
      IF (little_group) THEN
         operators = 0.0_dp
         DO link = 1, SIZE(map%weights)
            DO i = 1, 8
               operators(i, i, link) = 1.0_dp
            END DO
         END DO
         CALL kpoint_star_operator_defect(map, operators(:, :, :SIZE(map%weights)), &
                                          defect, scale, little_group=.TRUE.)
         IF (defect > 1.e-12_dp) ERROR STOP 'Auxiliary fixed-point operator used primary AO rotations'
         operators(2, 2, 1) = 1.1_dp
         CALL kpoint_star_operator_defect(map, operators(:, :, :SIZE(map%weights)), &
                                          defect, scale, little_group=.TRUE.)
         IF (defect < 1.e-4_dp) ERROR STOP 'Broken auxiliary fixed-point covariance was hidden'
      ELSE
         DO ik = 1, 2
            DO j = 1, 2
               DO i = 1, 8
                  coefficients(i, j, ik) = CMPLX(SIN(.17_dp*REAL(i + 2*j + 3*ik, dp)), &
                                                 COS(.23_dp*REAL(2*i - j + 4*ik, dp)), dp)
               END DO
            END DO
            density(:, :, ik) = MATMUL(coefficients(:, :, ik), CONJG(TRANSPOSE(coefficients(:, :, ik))))
         END DO
         CALL kpoint_star_density(map, density, expanded)
         CALL kpoint_star_orbitals(map, coefficients, orbitals)
         DO link = 1, SIZE(map%weights)
            ik = map%representative(link)
            CALL kpoint_cell_gauge_action(kpoint, ik, map%operation(link), map%vectors(:, link), &
                                          action, rotation, antiunitary, status, for_aux_fit=.TRUE., &
                                          original_atom_positions=original)
            IF (status /= 0) ERROR STOP 'Auxiliary cell-gauge action unavailable'
            expected = coefficients(:, :, ik)
            IF (antiunitary) expected = CONJG(expected)
            expected = MATMUL(action, expected)
            IF (MAXVAL(ABS(orbitals(:, :, link) - expected)) > 1.e-12_dp) THEN
               ERROR STOP 'Auxiliary orbital expansion used primary AO rotations'
            END IF
            IF (MAXVAL(ABS(expanded(:, :, link) - MATMUL(expected, CONJG(TRANSPOSE(expected))))) > 1.e-12_dp) THEN
               ERROR STOP 'Auxiliary density differs from transformed orbital factors'
            END IF
            operators(:, :, link) = expanded(:, :, link)
         END DO
         CALL kpoint_star_operator(map, operators(:, :, :SIZE(map%weights)), reduced)
         lhs = 0.0_dp
         rhs = 0.0_dp
         DO link = 1, SIZE(map%weights)
            lhs = lhs + map%weights(link)*REAL(SUM(CONJG(operators(:, :, link))*expanded(:, :, link)), dp)
         END DO
         DO ik = 1, 2
            rhs = rhs + kpoint%wkp(ik)*REAL(SUM(CONJG(reduced(:, :, ik))*density(:, :, ik)), dp)
         END DO
         IF (ABS(lhs - rhs) > 1.e-12_dp*MAX(1.0_dp, ABS(lhs), ABS(rhs))) THEN
            ERROR STOP 'Auxiliary symmetry operator is not the weighted density adjoint'
         END IF
         ! Mixed ADMM matrices need distinct rotations on their auxiliary and orbital indices.
         CALL kpoint_star_create(kpoint, [3, 3], primary_map, original_atom_positions=original)
         DO ik = 1, 2
            DO j = 1, 2
               DO i = 1, 6
                  primary_coefficients(i, j, ik) = CMPLX(COS(.31_dp*REAL(i + j + 2*ik, dp)), &
                                                         SIN(.37_dp*REAL(i - 2*j + ik, dp)), dp)
               END DO
            END DO
            cross(:, :, ik) = MATMUL(coefficients(:, :, ik), CONJG(TRANSPOSE(primary_coefficients(:, :, ik))))
         END DO
         CALL kpoint_star_orbitals(primary_map, primary_coefficients, primary_orbitals)
         CALL kpoint_star_density(map, cross, expanded, right_map=primary_map)
         DO link = 1, SIZE(map%weights)
            defect = MAXVAL(ABS(expanded(:, :, link) - &
                                MATMUL(orbitals(:, :, link), CONJG(TRANSPOSE(primary_orbitals(:, :, link))))))
            IF (defect > 1.e-12_dp) ERROR STOP 'Mixed symmetry map disagrees with its independent orbital factors'
            DO j = 1, 6
               DO i = 1, 8
                  cross_operators(i, j, link) = CMPLX(SIN(.19_dp*REAL(i + 2*j + link, dp)), &
                                                      COS(.29_dp*REAL(2*i - j + 3*link, dp)), dp)
               END DO
            END DO
         END DO
         CALL kpoint_star_operator(map, cross_operators(:, :, :SIZE(map%weights)), reduced, right_map=primary_map)
         lhs = 0.0_dp
         rhs = 0.0_dp
         DO link = 1, SIZE(map%weights)
            lhs = lhs + map%weights(link)*REAL(SUM(CONJG(cross_operators(:, :, link))*expanded(:, :, link)), dp)
         END DO
         DO ik = 1, 2
            rhs = rhs + kpoint%wkp(ik)*REAL(SUM(CONJG(reduced(:, :, ik))*cross(:, :, ik)), dp)
         END DO
         IF (ABS(lhs - rhs) > 1.e-12_dp*MAX(1.0_dp, ABS(lhs), ABS(rhs))) THEN
            ERROR STOP 'Mixed symmetry operator is not the weighted rectangular density adjoint'
         END IF
      END IF
      kpoint%full_grid = full_grid
      kpoint%wkp = weights
   END SUBROUTINE check_auxiliary_star

! **************************************************************************************************
!> \brief Check mesh reduction and atomic operation consistency without an SCF calculation.
!> \param x fractional atomic coordinates
!> \param h cell matrix in bohr
!> \param delta K290 symmetry tolerance
!> \param expected expected irreducible k-point count
!> \param fallback expected inversion fallback
!> \param closed whether to check closure of the retained atomic operations
!> \param full_grid keep every mesh point, including time-reversed partners
!> \param cartesian_half_turns ...
!> \param use_spglib_reduction ...
!> \param use_spglib_backend ...
!> \param integration_grids Shapes of the active real and reciprocal integration grids
!> \param expected_operations Expected size of the selected spatial group
!> \param proper_rotations_only exclude determinant-negative spatial operations
!> \param angular_rotations Reference rotations defining the atom-centered angular rule
! **************************************************************************************************
   SUBROUTINE check_mesh(x, h, delta, expected, fallback, closed, full_grid, cartesian_half_turns, &
                         use_spglib_reduction, use_spglib_backend, integration_grids, expected_operations, &
                         proper_rotations_only, angular_rotations)
      REAL(dp), INTENT(IN)                               :: x(:, :), h(3, 3), delta
      INTEGER, INTENT(IN)                                :: expected
      LOGICAL, INTENT(IN)                                :: fallback, closed
      LOGICAL, INTENT(IN), OPTIONAL                      :: full_grid, cartesian_half_turns, &
                                                            use_spglib_reduction, &
                                                            use_spglib_backend
      TYPE(crys_sym_grid_type), INTENT(IN), OPTIONAL     :: integration_grids(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: expected_operations
      LOGICAL, INTENT(IN), OPTIONAL                      :: proper_rotations_only
      REAL(dp), INTENT(IN), OPTIONAL                     :: angular_rotations(:, :, :)

      INTEGER                                            :: a, i, j, k
      LOGICAL                                            :: found, spglib
      REAL(dp)                                           :: full_points(3, 27), full_weights(27), &
                                                            PRODUCT(3, 3), rotation(3, 3)
      TYPE(csym_type)                                    :: csym

      spglib = .FALSE.
      IF (PRESENT(use_spglib_reduction)) spglib = use_spglib_reduction
      CALL crys_sym_gen(csym, x, types(:SIZE(x, 2)), h, delta=delta, use_spglib=spglib)
      IF (PRESENT(full_grid)) THEN
         CALL kpoint_gen(csym, [3, 3, 3], symm=.TRUE., full_grid=full_grid, &
                         cartesian_half_turns=cartesian_half_turns, &
                         use_spglib_reduction=use_spglib_reduction, use_spglib_backend=use_spglib_backend, &
                         integration_grids=integration_grids, proper_rotations_only=proper_rotations_only, &
                         angular_rotations=angular_rotations)
      ELSE
         CALL kpoint_gen(csym, [3, 3, 3], symm=.TRUE., shift=[0.0_dp, 0.0_dp, 0.0_dp], &
                         cartesian_half_turns=cartesian_half_turns, &
                         use_spglib_reduction=use_spglib_reduction, use_spglib_backend=use_spglib_backend, &
                         integration_grids=integration_grids, proper_rotations_only=proper_rotations_only, &
                         angular_rotations=angular_rotations)
      END IF
      IF (csym%nkpoint /= expected) ERROR STOP "Incorrect irreducible mesh size"
      IF (csym%inversion_only .NEQV. fallback) ERROR STOP "Incorrect orbit-guard decision"
      IF (ABS(SUM(csym%wkpoint) - 27.0_dp) > 1.0e-12_dp) ERROR STOP "Incorrect weight sum"
      IF (ANY(csym%kplink <= 0)) ERROR STOP "Incomplete mesh mapping"
      IF (PRESENT(expected_operations)) THEN
         IF (csym%nrtot /= expected_operations) ERROR STOP 'Incorrect integration-grid symmetry group size'
      END IF
      IF (PRESENT(full_grid)) THEN
         IF (full_grid) THEN
            DO i = 1, 27
               IF (ANY(csym%kplink(:, i) /= i)) ERROR STOP "Full mesh has a reduced point mapping"
            END DO
            IF (ANY(ABS(csym%wkpoint - 1.0_dp) > 1.0e-12_dp)) ERROR STOP "Full mesh has reduced weights"
            IF (ANY(ABS(csym%xkpoint - csym%kpmesh) > 1.0e-12_dp)) ERROR STOP "Full mesh reordered points"
         END IF
      END IF
      IF (PRESENT(cartesian_half_turns)) THEN
         IF (cartesian_half_turns) THEN
            IF (csym%nrtot /= 4) ERROR STOP "Incorrect Cartesian half-turn group size"
            DO k = 1, csym%nrtot
               IF (.NOT. crys_sym_cartesian_halfturn(csym%rt(:, :, k))) ERROR STOP "Non-half-turn operation retained"
            END DO
         END IF
      END IF
      DO k = 1, csym%nrtot
         IF (PRESENT(proper_rotations_only)) THEN
            IF (proper_rotations_only) THEN
               IF (det_3x3(csym%rt(:, :, k)) <= 0.0_dp) ERROR STOP 'Improper spatial operation retained'
            END IF
         END IF
         IF (PRESENT(integration_grids)) THEN
            rotation = MATMUL(inv_3x3(h), MATMUL(csym%rt(:, :, k), h))
            IF (.NOT. crys_sym_grid_compatible(rotation, csym%vt(:, k), integration_grids)) THEN
               ERROR STOP 'Retained operation does not preserve the integration grid'
            END IF
         END IF
         DO a = 1, SIZE(x, 2)
            IF (COUNT(csym%f0(:, k) == a) /= 1) ERROR STOP "Nonbijective atom mapping"
         END DO
         IF (ANY(types(csym%f0(:, k)) /= types(:SIZE(x, 2)))) ERROR STOP "Atom types not preserved"
      END DO
      IF (closed) THEN
         DO i = 1, csym%nrtot
            DO j = 1, csym%nrtot
               product = MATMUL(csym%rt(:, :, i), csym%rt(:, :, j))
               found = .FALSE.
               DO k = 1, csym%nrtot
                  IF (MAXVAL(ABS(product - csym%rt(:, :, k))) > 1.0e-12_dp) CYCLE
                  IF (ANY(csym%f0(csym%f0(:, j), i) /= csym%f0(:, k))) CYCLE
                  found = .TRUE.
               END DO
               IF (.NOT. found) ERROR STOP "Operation group not closed"
            END DO
         END DO
      END IF
      IF (PRESENT(proper_rotations_only)) THEN
         IF (proper_rotations_only) THEN
            full_points = csym%kpmesh
            full_weights = 1.0_dp
            CALL release_csym_type(csym)
            CALL crys_sym_gen(csym, x, types(:SIZE(x, 2)), h, delta=delta, use_spglib=spglib)
            CALL kpoint_gen_general(csym, full_points, full_weights, symm=.TRUE., full_grid=full_grid, &
                                    proper_rotations_only=.TRUE., cartesian_half_turns=cartesian_half_turns, &
                                    use_spglib_reduction=use_spglib_reduction, use_spglib_backend=use_spglib_backend, &
                                    integration_grids=integration_grids, angular_rotations=angular_rotations)
            IF (csym%nkpoint /= expected) ERROR STOP 'Incorrect proper GENERAL mesh size'
            IF (ABS(SUM(csym%wkpoint) - 27.0_dp) > 1.e-12_dp) ERROR STOP 'Incorrect proper GENERAL weights'
            IF (ANY(csym%kplink <= 0)) ERROR STOP 'Incomplete proper GENERAL mesh'
            IF (PRESENT(expected_operations)) THEN
               IF (csym%nrtot /= expected_operations) ERROR STOP 'Incorrect proper GENERAL group size'
            END IF
            DO k = 1, csym%nrtot
               IF (det_3x3(csym%rt(:, :, k)) <= 0.0_dp) ERROR STOP 'Improper GENERAL operation retained'
            END DO
         END IF
      END IF
      CALL release_csym_type(csym)
   END SUBROUTINE check_mesh
END PROGRAM kpsym_unittest

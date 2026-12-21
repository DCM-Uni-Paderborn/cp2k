!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Inverse Bloch density and operator maps on native Quickstep k-point groups.
!>        This development bridge keeps AO contractions replicated. Point integrals use the
!>        native PW communicator; group density matrices contribute from one group rank only.
!>        It does not select a representation or replace the SCF operator provider.
! **************************************************************************************************
MODULE qs_upf_inverse_kpoints
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_clear,&
                                              dbcsr_finalize,&
                                              dbcsr_get_info,&
                                              dbcsr_get_stored_coordinates,&
                                              dbcsr_p_type,&
                                              dbcsr_put_block,&
                                              dbcsr_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_submatrix
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_create,&
                                              kpoint_star_density,&
                                              kpoint_star_matrix,&
                                              kpoint_star_operator
   USE kpoint_types,                    ONLY: kpoint_env_type,&
                                              kpoint_star_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_comm_type
   USE particle_types,                  ONLY: particle_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_upf_inverse_augmentation,     ONLY: qs_upf_inverse_augmentation_fourier_collocate,&
                                              qs_upf_inverse_augmentation_fourier_integrate,&
                                              qs_upf_inverse_augmentation_prepare
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_grid_collocate_dense,&
                                              qs_upf_inverse_grid_integrate_dense,&
                                              qs_upf_inverse_grid_metric_dense,&
                                              qs_upf_inverse_grid_prepare,&
                                              qs_upf_inverse_matrix_gather
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_kpoints_type
   USE upf_inverse,                     ONLY: upf_inverse_kinetic_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_kpoints_type, qs_upf_inverse_kpoints_prepare, &
             qs_upf_inverse_kpoints_release
   PUBLIC :: qs_upf_inverse_kpoints_density, qs_upf_inverse_kpoints_collocate
   PUBLIC :: qs_upf_inverse_kpoints_density_representative
   PUBLIC :: qs_upf_inverse_kpoints_images
   PUBLIC :: qs_upf_inverse_kpoints_image_operator
   PUBLIC :: qs_upf_inverse_kpoints_integrate, qs_upf_inverse_kpoints_metric, &
             qs_upf_inverse_kpoints_distribute
   PUBLIC :: qs_upf_inverse_kpoints_metric_dense
   PUBLIC :: qs_upf_inverse_kpoints_native_operator
   PUBLIC :: qs_upf_inverse_kpoints_original_operator
   PUBLIC :: qs_upf_inverse_kpoints_release_operators

CONTAINS

! **************************************************************************************************
!> \brief Prepare each actual Bloch vector on the same physical-cell PW grid.
!>        All world ranks participate in the same point-integral sequence. Time-reversed
!>        Spatial partners use physical-cell AO actions and their weighted density/operator adjoints.
!> \param ks_env Live native KS environment with initialized k-point groups and bases.
!> \param grid Native physical-cell grid.
!> \param images Fixed physical-cell images of the Gaussian and original radial fields.
!> \param frame New bridge; the native environment is unchanged.
!> \param info Factorization status; nonzero releases the partially prepared bridge.
!> \param atom_local Optional one-center reconstruction for every native Bloch vector.
!> \param direct Use original projectors and soft orbitals without reconstruction.
!> \param store_fields Override the bounded default cache for dense reference or streamed evaluation.
!> \param basis_type Native basis role, ORB by default. Auxiliary fields use the auxiliary group matrices.
!> \param center_rotations Fixed reference group for the full GAPW atom integrals.
!> \param refine Use moving atomic quadrature for the compact orbital products at every k-point.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_prepare(ks_env, grid, images, frame, info, atom_local, direct, store_fields, &
                                             basis_type, center_rotations, refine)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_grid_type), INTENT(IN)                     :: grid
      INTEGER, INTENT(IN)                                :: images(:, :)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(OUT)     :: frame
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct, store_fields
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: basis_type
      REAL(dp), INTENT(IN), OPTIONAL                     :: center_rotations(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: refine

      CHARACTER(LEN=16)                                  :: role
      INTEGER                                            :: atom, ik, kind
      INTEGER, ALLOCATABLE                               :: sizes(:)
      INTEGER, POINTER                                   :: primary_sizes(:)
      LOGICAL                                            :: auxiliary, sizes_match
      REAL(dp)                                           :: folding_error
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: overlap(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, kpoints=kpoints, matrix_s_kp=overlap)
      CPASSERT(ASSOCIATED(kpoints))
      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms)
      role = 'ORB'
      IF (PRESENT(basis_type)) role = basis_type
      SELECT CASE (TRIM(role))
      CASE ('ORB')
         auxiliary = .FALSE.
         CPASSERT(ASSOCIATED(kpoints%kp_env))
         CPASSERT(ASSOCIATED(overlap))
         CALL dbcsr_get_info(overlap(1, 1)%matrix, row_blk_size=primary_sizes)
         ALLOCATE (sizes(SIZE(primary_sizes)))
         sizes(:) = primary_sizes
      CASE ('AUX_FIT', 'AUX_FIT_SOFT')
         auxiliary = .TRUE.
         CPASSERT(ASSOCIATED(kpoints%kp_aux_env))
         CALL get_ks_env(ks_env, qs_kind_set=kinds)
         ALLOCATE (sizes(SIZE(atoms)))
         DO atom = 1, SIZE(atoms)
            CPASSERT(ASSOCIATED(atoms(atom)%atomic_kind))
            kind = atoms(atom)%atomic_kind%kind_number
            CPASSERT(kind >= 1 .AND. kind <= SIZE(kinds))
            CALL get_qs_kind(kinds(kind), basis_set=basis, basis_type=TRIM(role))
            CPASSERT(ASSOCIATED(basis))
            sizes(atom) = basis%nsgf
         END DO
      CASE DEFAULT
         CPABORT('Invalid native basis role for inverse Bloch fields')
      END SELECT
      ALLOCATE (frame%native_cell_shifts(3, SIZE(atoms)))
      DO atom = 1, SIZE(atoms)
         frame%native_cell_shifts(:, atom) = NINT(MATMUL(cell%h_inv, atoms(atom)%r - pbc(atoms(atom)%r, cell)))
         folding_error = NORM2(atoms(atom)%r - pbc(atoms(atom)%r, cell) - &
                               MATMUL(cell%hmat, REAL(frame%native_cell_shifts(:, atom), dp)))
         CPASSERT(folding_error < 1.e-9_dp)
      END DO
      CPASSERT(kpoints%nkp > 0)
      CPASSERT(ASSOCIATED(kpoints%para_env_kp))
      CPASSERT(ALL(kpoints%wkp >= 0.0_dp))
      IF (.NOT. (ABS(SUM(kpoints%wkp) - 1.0_dp) <= 128.0_dp*EPSILON(1.0_dp)*kpoints%nkp)) THEN
         CPABORT("Inconsistent k-point weights or cell shifts")
      END IF
      frame%kpoints => kpoints
      frame%kp_range = kpoints%kp_range
      ! Explicit Bloch fields are centered at the original, unfolded particle positions.
      CALL kpoint_star_create(kpoints, sizes, frame%star, for_aux_fit=auxiliary, original_atom_positions=.TRUE.)
      ALLOCATE (frame%reduced_k, SOURCE=frame%star%vectors)
      ALLOCATE (frame%weights, SOURCE=frame%star%weights)
      ALLOCATE (frame%frames(SIZE(frame%weights)))
      DO ik = 1, SIZE(frame%weights)
         CALL qs_upf_inverse_grid_prepare(ks_env, grid, images, frame%reduced_k(:, ik), frame%frames(ik), info, &
                                          atom_local, direct, store_fields, basis_type=role, center_rotations=center_rotations, &
                                          refine=refine)
         IF (info /= 0) THEN
            CALL qs_upf_inverse_kpoints_release(frame)
            RETURN
         END IF
         CPASSERT(SIZE(frame%frames(ik)%ao%ao_first) == SIZE(sizes))
         sizes_match = ALL(frame%frames(ik)%ao%ao_last - frame%frames(ik)%ao%ao_first + 1 == sizes)
         CPASSERT(sizes_match)
      END DO
      frame%nao = SIZE(frame%frames(1)%ao%soft, 2)
      CALL qs_upf_inverse_augmentation_prepare(ks_env, frame%frames(1)%ao, frame%augmentation)
      info = 0
   END SUBROUTINE qs_upf_inverse_kpoints_prepare

! **************************************************************************************************
!> \brief Release owned inverse fields; the native group environment remains borrowed.
!> \param frame ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_release(frame)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(INOUT)   :: frame

      IF (ALLOCATED(frame%frames)) DEALLOCATE (frame%frames)
      IF (ALLOCATED(frame%augmentation%kinds)) DEALLOCATE (frame%augmentation%kinds)
      IF (ALLOCATED(frame%reduced_k)) DEALLOCATE (frame%reduced_k)
      IF (ALLOCATED(frame%weights)) DEALLOCATE (frame%weights)
      IF (ALLOCATED(frame%native_cell_shifts)) DEALLOCATE (frame%native_cell_shifts)
      frame%star = kpoint_star_type()
      NULLIFY (frame%kpoints)
      frame%nao = 0
      frame%kp_range = 0
   END SUBROUTINE qs_upf_inverse_kpoints_release

! **************************************************************************************************
!> \brief Gather native unweighted P(k) with occupations and its actual imaginary sign.
!>        FM gathering is collective within each owning group. Only its source rank
!>        contributes to the following world reduction, independently of BLACS layout.
!>        Auxiliary group matrices retain native folded-atom coordinates. Convert them once
!>        to the physical AO coordinates before expanding the star. Explicit matrices supplied
!>        to the image interface already use physical coordinates and bypass this conversion.
!> \param frame ...
!> \param spin Native spin index.
!> \param density New replicated AO matrices, indexed by global k; no k weights applied.
!> \param energy_weighted Gather the prepared native W(k), without using the accepted-P cache.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_density(frame, spin, density, energy_weighted)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: spin
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: density(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: energy_weighted

      COMPLEX(dp), ALLOCATABLE                           :: representatives(:, :, :)
      INTEGER                                            :: ik, local
      LOGICAL                                            :: use_energy_weighted
      REAL(dp)                                           :: defect, tolerance
      TYPE(kpoint_env_type), POINTER                     :: environments(:)

      CALL check_live(frame)
      CALL native_environments(frame, environments)
      use_energy_weighted = .FALSE.
      IF (PRESENT(energy_weighted)) use_energy_weighted = energy_weighted
      ALLOCATE (density(frame%nao, frame%nao, frame%kpoints%nkp))
      density = CMPLX(0.0_dp, 0.0_dp, dp)
      DO local = 1, SIZE(environments)
         ik = frame%kp_range(1) + local - 1
         CALL owned_density(frame, local, spin, use_energy_weighted, density(:, :, ik))
      END DO
      DO ik = 1, frame%kpoints%nkp
         CALL frame%kpoints%para_env%sum(density(:, :, ik))
         IF (frame%star%for_aux_fit) CALL unfold_auxiliary_density(frame, ik, density(:, :, ik))
         defect = MAXVAL(ABS(density(:, :, ik) - CONJG(TRANSPOSE(density(:, :, ik)))))
         tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(density(:, :, ik))))
         CPASSERT(defect <= tolerance)
      END DO
      CALL MOVE_ALLOC(density, representatives)
      CALL kpoint_star_density(frame%star, representatives, density)
   END SUBROUTINE qs_upf_inverse_kpoints_density

! **************************************************************************************************
!> \brief Gather one unweighted representative density in the original atom coordinates.
!>        Collective over the world communicator. Only the owning group gathers its native tiles.
!>        Callers can expand its physical partners without storing all k-point density matrices.
!> \param frame Native Bloch map.
!> \param spin Physical spin index.
!> \param representative Global irreducible k-point index.
!> \param density New replicated AO matrix, without its k-point weight.
!> \param energy_weighted Use the native energy-weighted matrix instead of the accepted density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_density_representative(frame, spin, representative, density, energy_weighted)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: spin, representative
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: density(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: energy_weighted

      INTEGER                                            :: local
      LOGICAL                                            :: weighted
      REAL(dp)                                           :: defect, tolerance

      CALL check_live(frame)
      CPASSERT(representative >= 1 .AND. representative <= frame%kpoints%nkp)
      weighted = .FALSE.
      IF (PRESENT(energy_weighted)) weighted = energy_weighted
      ALLOCATE (density(frame%nao, frame%nao), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      IF (representative >= frame%kp_range(1) .AND. representative <= frame%kp_range(2)) THEN
         local = representative - frame%kp_range(1) + 1
         CALL owned_density(frame, local, spin, weighted, density)
      END IF
      CALL frame%kpoints%para_env%sum(density)
      IF (frame%star%for_aux_fit) CALL unfold_auxiliary_density(frame, representative, density)
      defect = MAXVAL(ABS(density - CONJG(TRANSPOSE(density))))
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(density)))
      CPASSERT(defect <= tolerance)
   END SUBROUTINE qs_upf_inverse_kpoints_density_representative

! **************************************************************************************************
!> \brief Gather one group-owned density; only its source rank contributes outside that group.
!> \param frame Native Bloch map.
!> \param local Group-local k-point index.
!> \param spin Physical spin index.
!> \param weighted Select the native energy-weighted density.
!> \param density Group contribution, without its k-point weight.
! **************************************************************************************************
   SUBROUTINE owned_density(frame, local, spin, weighted, density)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: local, spin
      LOGICAL, INTENT(IN)                                :: weighted
      COMPLEX(dp), INTENT(OUT)                           :: density(:, :)

      REAL(dp), ALLOCATABLE                              :: real_part(:, :)
      TYPE(kpoint_env_type), POINTER                     :: environments(:), kp

      CALL native_environments(frame, environments)
      CPASSERT(local >= 1 .AND. local <= SIZE(environments))
      kp => environments(local)
      CPASSERT(ASSOCIATED(kp))
      CPASSERT(kp%nkpoint == frame%kp_range(1) + local - 1)
      CPASSERT(ASSOCIATED(kp%density_struct))
      CPASSERT(kp%density_struct%nrow_global == frame%nao)
      CPASSERT(kp%density_struct%ncol_global == frame%nao)
      CPASSERT(spin >= 1 .AND. spin <= SIZE(kp%mos))
      IF (.NOT. weighted .AND. .NOT. frame%star%for_aux_fit .AND. ALLOCATED(frame%kpoints%native_density)) THEN
         CALL cp_cfm_get_submatrix(frame%kpoints%native_density(local, spin), density)
      ELSE IF (frame%kpoints%use_real_wfn) THEN
         ALLOCATE (real_part(frame%nao, frame%nao))
         IF (weighted) THEN
            CPASSERT(ASSOCIATED(kp%wmat))
            CALL cp_fm_get_submatrix(kp%wmat(spin), real_part)
         ELSE
            CPASSERT(ASSOCIATED(kp%pmat))
            CALL cp_fm_get_submatrix(kp%pmat(spin), real_part)
         END IF
         density(:, :) = CMPLX(real_part, 0.0_dp, dp)
      ELSE IF (weighted) THEN
         CPASSERT(ASSOCIATED(kp%cwmat))
         CALL cp_cfm_get_submatrix(kp%cwmat(spin), density)
      ELSE
         CPASSERT(ASSOCIATED(kp%cpmat))
         CALL cp_cfm_get_submatrix(kp%cpmat(spin), density)
      END IF
      IF (.NOT. frame%kpoints%para_env_kp%is_source()) density = CMPLX(0.0_dp, 0.0_dp, dp)
   END SUBROUTINE owned_density

! **************************************************************************************************
!> \brief Express a native auxiliary density in the original unwrapped-atom Gaussian coordinates.
!>        Multiply P_ab by exp(+i k (L_a-L_b)) before using the physical-coordinate fields.
!>        This changes only the gathered copy. The auxiliary FM owner keeps its native convention.
!> \param frame Auxiliary physical-cell fields and original atom folding shifts L.
!> \param ik Global representative k point, before the physical star expansion.
!> \param density Unweighted gathered native P, overwritten in physical AO coordinates.
! **************************************************************************************************
   SUBROUTINE unfold_auxiliary_density(frame, ik, density)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: ik
      COMPLEX(dp), INTENT(INOUT)                         :: density(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: phase(:)
      INTEGER                                            :: column

      CPASSERT(frame%star%for_aux_fit)
      CPASSERT(ALL(SHAPE(density) == [frame%nao, frame%nao]))
      CPASSERT(ALLOCATED(frame%native_cell_shifts))
      IF (ALL(frame%native_cell_shifts == 0)) RETURN
      CALL native_basis_phase(frame, ik, phase)
      DO column = 1, frame%nao
         density(:, column) = CONJG(phase)*density(:, column)*phase(column)
      END DO
   END SUBROUTINE unfold_auxiliary_density

! **************************************************************************************************
!> \brief Convert an original-coordinate operator to its native coefficient coordinates.
!>        Auxiliary coefficients use folded atoms. Installed primary inverse coefficients already
!>        use original coordinates. Reduce physical symmetry partners before calling this map.
!>        The rectangular case supplies the mixed metric required by the native ADMM projection.
!> \param frame Row basis with live native k-point owners.
!> \param original Operators in irreducible representative order, without k-point weights.
!> \param native New operators in the native row and column coefficient conventions.
!> \param right_frame Optional distinct column basis on the same native mesh.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_native_operator(frame, original, native, right_frame)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         TARGET                                          :: frame
      COMPLEX(dp), INTENT(IN)                            :: original(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: native(:, :, :)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         OPTIONAL, TARGET                                :: right_frame

      CALL convert_basis_matrix(frame, original, native, .TRUE., right_frame)
   END SUBROUTINE qs_upf_inverse_kpoints_native_operator

! **************************************************************************************************
!> \brief Express a native coefficient map or operator in the original atom coordinates.
!>        The rectangular case has independent row and column bases. This unitary inverse
!>        precedes physical star expansion and applies no mesh weights or Hermitian completion.
!> \param frame Native row basis, including its atom folding shifts.
!> \param native Matrices in native irreducible representative order.
!> \param original New matrices in original-coordinate irreducible representative order.
!> \param right_frame Optional independent column basis on the same native mesh.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_original_operator(frame, native, original, right_frame)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         TARGET                                          :: frame
      COMPLEX(dp), INTENT(IN)                            :: native(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: original(:, :, :)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         OPTIONAL, TARGET                                :: right_frame

      CALL convert_basis_matrix(frame, native, original, .FALSE., right_frame)
   END SUBROUTINE qs_upf_inverse_kpoints_original_operator

! **************************************************************************************************
!> \brief Apply either direction of the same native basis phase convention.
!> \param frame Row basis.
!> \param source Irreducible matrices in the supplied coordinates.
!> \param RESULT New matrices in the requested coordinates.
!> \param to_native True for original to native coordinates, false for its unitary inverse.
!> \param right_frame Optional independent column basis.
! **************************************************************************************************
   SUBROUTINE convert_basis_matrix(frame, source, RESULT, to_native, right_frame)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         TARGET                                          :: frame
      COMPLEX(dp), INTENT(IN)                            :: source(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: result(:, :, :)
      LOGICAL, INTENT(IN)                                :: to_native
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         OPTIONAL, TARGET                                :: right_frame

      COMPLEX(dp), ALLOCATABLE                           :: left_phase(:), right_phase(:)
      INTEGER                                            :: column, ik
      TYPE(qs_upf_inverse_kpoints_type), POINTER         :: right

      CALL check_live(frame)
      right => frame
      IF (PRESENT(right_frame)) THEN
         right => right_frame
         CALL check_live(right)
         CPASSERT(ASSOCIATED(frame%kpoints, right%kpoints))
      END IF
      CPASSERT(ALL(SHAPE(source) == [frame%nao, right%nao, frame%kpoints%nkp]))
      ALLOCATE (RESULT, MOLD=source)
      DO ik = 1, frame%kpoints%nkp
         CALL native_basis_phase(frame, ik, left_phase)
         CALL native_basis_phase(right, ik, right_phase)
         IF (.NOT. to_native) THEN
            left_phase(:) = CONJG(left_phase)
            right_phase(:) = CONJG(right_phase)
         END IF
         DO column = 1, right%nao
            RESULT(:, column, ik) = left_phase*source(:, column, ik)*CONJG(right_phase(column))
         END DO
      END DO
   END SUBROUTINE convert_basis_matrix

! **************************************************************************************************
!> \brief Diagonal phase taking original-coordinate coefficients to the native basis convention.
!> \param frame Installed inverse ORB coordinates or folded native AUX_FIT coordinates.
!> \param ik Global irreducible k-point index.
!> \param phase New diagonal entries of the unitary coefficient map.
! **************************************************************************************************
   SUBROUTINE native_basis_phase(frame, ik, phase)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: ik
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: phase(:)

      INTEGER                                            :: atom, first, last

      CPASSERT(ik >= 1 .AND. ik <= frame%kpoints%nkp)
      ALLOCATE (phase(frame%nao), SOURCE=CMPLX(1.0_dp, 0.0_dp, dp))
      IF (.NOT. frame%star%for_aux_fit) RETURN
      CPASSERT(ALLOCATED(frame%native_cell_shifts))
      IF (ALL(frame%native_cell_shifts == 0)) RETURN
      CPASSERT(ALLOCATED(frame%frames))
      CPASSERT(SIZE(frame%frames) > 0)
      IF (.NOT. (SIZE(frame%native_cell_shifts, 2) == SIZE(frame%frames(1)%ao%ao_first))) THEN
         CPABORT("Inconsistent k-point weights or cell shifts")
      END IF
      DO atom = 1, SIZE(frame%native_cell_shifts, 2)
         first = frame%frames(1)%ao%ao_first(atom)
         last = frame%frames(1)%ao%ao_last(atom)
         IF (last < first) CYCLE
         phase(first:last) = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(frame%kpoints%xkp(:, ik), &
                                                                  REAL(frame%native_cell_shifts(:, atom), dp)), dp))
      END DO
   END SUBROUTINE native_basis_phase

! **************************************************************************************************
!> \brief Construct current real image densities for native RI exchange in the physical-cell gauge.
!>        Gather the live Bloch density, including symmetry partners, without borrowing the stale
!>        Gaussian image cache. Reconstruction can couple AO pairs outside the Gaussian neighbor list.
!> \param frame ...
!> \param spin ...
!> \param images Integer translations of the original cell used by inverse transition integrals.
!> \param matrices Existing nonsymmetric image matrices, overwritten with all owned AO blocks.
!> \param density_matrices Optional unweighted Hermitian matrices for every physical Bloch contribution.
!>        They use the same cell gauge and symmetry expansion as the live density, and may be indefinite.
!>        This permits density responses without changing the accepted native density or RI history.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_images(frame, spin, images, matrices, density_matrices)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: spin, images(:, :)
      TYPE(dbcsr_p_type), INTENT(INOUT)                  :: matrices(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: density_matrices(:, :, :)

      COMPLEX(dp)                                        :: phase
      COMPLEX(dp), ALLOCATABLE                           :: density(:, :, :)
      INTEGER                                            :: a, b, first_a, first_b, image, k, &
                                                            last_a, last_b, owner
      REAL(dp)                                           :: angle, defect, tolerance
      REAL(dp), ALLOCATABLE                              :: matrix(:, :)
      TYPE(mp_comm_type)                                 :: comm

      CPASSERT(SIZE(images, 1) == 3)
      CPASSERT(SIZE(images, 2) == SIZE(matrices))
      IF (PRESENT(density_matrices)) THEN
         CALL check_live(frame)
         CPASSERT(SIZE(density_matrices, 1) == frame%nao)
         CPASSERT(SIZE(density_matrices, 2) == frame%nao)
         CPASSERT(SIZE(density_matrices, 3) == SIZE(frame%weights))
         DO k = 1, SIZE(frame%weights)
            defect = MAXVAL(ABS(density_matrices(:, :, k) - CONJG(TRANSPOSE(density_matrices(:, :, k)))))
            tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(density_matrices(:, :, k))))
            CPASSERT(defect <= tolerance)
         END DO
         ALLOCATE (density, SOURCE=density_matrices)
      ELSE
         CALL qs_upf_inverse_kpoints_density(frame, spin, density)
      END IF
      ALLOCATE (matrix(frame%nao, frame%nao))
      DO image = 1, SIZE(matrices)
         matrix = 0.0_dp
         CALL dbcsr_get_info(matrices(image)%matrix, group=comm)
         CALL dbcsr_clear(matrices(image)%matrix)
         DO b = 1, SIZE(frame%frames(1)%ao%ao_first)
            first_b = frame%frames(1)%ao%ao_first(b)
            last_b = frame%frames(1)%ao%ao_last(b)
            DO a = 1, SIZE(frame%frames(1)%ao%ao_first)
               CALL dbcsr_get_stored_coordinates(matrices(image)%matrix, a, b, owner)
               IF (owner /= comm%mepos) CYCLE
               first_a = frame%frames(1)%ao%ao_first(a)
               last_a = frame%frames(1)%ao%ao_last(a)
               DO k = 1, SIZE(frame%weights)
                  angle = twopi*DOT_PRODUCT(frame%reduced_k(:, k), &
                                            REAL(images(:, image) + frame%native_cell_shifts(:, a) - &
                                                 frame%native_cell_shifts(:, b), dp))
                  phase = CMPLX(COS(angle), -SIN(angle), dp)
                  matrix(first_a:last_a, first_b:last_b) = matrix(first_a:last_a, first_b:last_b) + &
                                                         frame%weights(k)*REAL(phase*density(first_a:last_a, first_b:last_b, k), dp)
               END DO
               CALL dbcsr_put_block(matrices(image)%matrix, a, b, matrix(first_a:last_a, first_b:last_b))
            END DO
         END DO
         CALL dbcsr_finalize(matrices(image)%matrix)
      END DO
   END SUBROUTINE qs_upf_inverse_kpoints_images

! **************************************************************************************************
!> \brief Return one real image operator's unweighted Bloch contributions, adjoint to image density.
!> \param frame ...
!> \param image Original-cell translation of the nonsymmetric image operator.
!> \param matrix Real nonsymmetric image operator with native AO ownership.
!> \param operators New full-contribution Bloch operators, without mesh weights.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_image_operator(frame, image, matrix, operators)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      INTEGER, INTENT(IN)                                :: image(3)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: operators(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :)
      INTEGER                                            :: a, b, first_a, first_b, k, last_a, last_b
      REAL(dp)                                           :: angle

      CALL check_live(frame)
      CALL qs_upf_inverse_matrix_gather(frame%frames(1)%ao, matrix, dense)
      ALLOCATE (operators(frame%nao, frame%nao, SIZE(frame%weights)))
      DO k = 1, SIZE(frame%weights)
         DO b = 1, SIZE(frame%native_cell_shifts, 2)
            first_b = frame%frames(1)%ao%ao_first(b)
            last_b = frame%frames(1)%ao%ao_last(b)
            DO a = 1, SIZE(frame%native_cell_shifts, 2)
               first_a = frame%frames(1)%ao%ao_first(a)
               last_a = frame%frames(1)%ao%ao_last(a)
               angle = twopi*DOT_PRODUCT(frame%reduced_k(:, k), &
                                         REAL(image + frame%native_cell_shifts(:, a) - frame%native_cell_shifts(:, b), dp))
               operators(first_a:last_a, first_b:last_b, k) = &
                  CMPLX(COS(angle), SIN(angle), dp)*dense(first_a:last_a, first_b:last_b)
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_kpoints_image_operator

! **************************************************************************************************
!> \brief Sum native k-point densities with their mesh weights exactly once.
!>        Original Fourier Q is shared and periodic. Sum W(k) P(k) W(k)^dagger before applying Q.
!>        Independent original-wave kernels are required to augment the smooth kinetic density.
!> \param frame ...
!> \param spin ...
!> \param density Overwritten native total spin density.
!> \param gradient Optional overwritten physical Cartesian gradient.
!> \param tau Overwritten smooth kinetic density.
!> \param kinetic Optional independent original-wave valence kinetic kernels, indexed by kind.
!> \param orbital_fields Include soft-orbital fields. False returns only the requested augmentation.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_collocate(frame, spin, density, gradient, tau, kinetic, orbital_fields)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(INOUT)   :: frame
      INTEGER, INTENT(IN)                                :: spin
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: density
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: gradient(3)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: tau
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: orbital_fields

      COMPLEX(dp), ALLOCATABLE                           :: matrix(:, :), projected(:, :), &
                                                            representative(:, :), &
                                                            total_projected(:, :)
      INTEGER                                            :: axis, ik, nproj, rep
      TYPE(pw_r3d_rs_type)                               :: part, tpart
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: dpart(:)

      CALL check_live(frame)
      ALLOCATE (matrix(frame%nao, frame%nao))
      nproj = SIZE(frame%frames(1)%ao%coefficients, 1)
      ALLOCATE (projected(nproj, nproj), total_projected(nproj, nproj))
      total_projected = CMPLX(0.0_dp, 0.0_dp, dp)
      CALL part%create(density%pw_grid)
      CALL tpart%create(density%pw_grid)
      density%array = 0.0_dp
      tau%array = 0.0_dp
      IF (PRESENT(gradient)) THEN
         ALLOCATE (dpart(3))
         DO axis = 1, 3
            CALL dpart(axis)%create(density%pw_grid)
            gradient(axis)%array = 0.0_dp
         END DO
      END IF
      DO rep = 1, frame%kpoints%nkp
         CALL qs_upf_inverse_kpoints_density_representative(frame, spin, rep, representative)
         DO ik = 1, SIZE(frame%weights)
            IF (frame%star%representative(ik) /= rep) CYCLE
            CALL kpoint_star_matrix(frame%star, ik, representative, matrix, .FALSE.)
            matrix = frame%weights(ik)*matrix
            CALL qs_upf_inverse_grid_collocate_dense(frame%frames(ik), matrix, part, dpart, tpart, &
                                                     projector_density=projected, kinetic=kinetic, &
                                                     orbital_fields=orbital_fields)
            total_projected(:, :) = total_projected + projected
            density%array = density%array + part%array
            tau%array = tau%array + tpart%array
            IF (PRESENT(gradient)) THEN
               DO axis = 1, 3
                  gradient(axis)%array = gradient(axis)%array + dpart(axis)%array
               END DO
            END IF
         END DO
      END DO
      ! The original magnetic-projector order and atomic positions are common to every frame.
      CALL qs_upf_inverse_augmentation_fourier_collocate(frame%frames(1)%ao, frame%augmentation, &
                                                         total_projected, density, gradient)
      CALL part%release()
      CALL tpart%release()
      IF (PRESENT(gradient)) THEN
         DO axis = 1, 3
            CALL dpart(axis)%release()
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_kpoints_collocate

! **************************************************************************************************
!> \brief Integrate the matching inverse density adjoint into native complex group matrices.
!> \param frame ...
!> \param vdensity Unweighted potential conjugate to density.
!> \param vgradient Unweighted potentials conjugate to grad(n), not sigma.
!> \param vtau Potential conjugate to smooth tau only.
!> \param operators New owned CFM array, indexed by local k; release after use.
!> \param dense Optional replicated operators indexed by global k, without mesh weights.
!> \param kinetic Optional independent valence kinetic kernels; omitted for the bare soft kinetic operator.
!> \param orbital_fields Include soft-orbital fields. False returns only the requested augmentation.
!> \param charge Include original Fourier Q. False for a purely kinetic-density potential.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_integrate(frame, vdensity, vgradient, vtau, operators, dense, kinetic, &
                                               orbital_fields, charge)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(INOUT)   :: frame
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity, vgradient(3), vtau
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: operators(:)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: dense(:, :, :)
      TYPE(upf_inverse_kinetic_type), INTENT(IN), &
         OPTIONAL                                        :: kinetic(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: orbital_fields, charge

      COMPLEX(dp), ALLOCATABLE                           :: all_k(:, :, :), matrix(:, :), &
                                                            projected(:, :)
      INTEGER                                            :: ik, nproj
      LOGICAL                                            :: use_charge

      CALL check_live(frame)
      use_charge = .TRUE.
      IF (PRESENT(charge)) use_charge = charge
      IF (use_charge) THEN
         ! Q has the same projector order and geometry for the entire Bloch mesh.
         nproj = SIZE(frame%frames(1)%ao%coefficients, 1)
         ALLOCATE (projected(nproj, nproj))
         CALL qs_upf_inverse_augmentation_fourier_integrate(frame%frames(1)%ao, frame%augmentation, &
                                                            vdensity, vgradient, projected)
      END IF
      ALLOCATE (all_k(frame%nao, frame%nao, SIZE(frame%weights)))
      DO ik = 1, SIZE(frame%weights)
         CALL qs_upf_inverse_grid_integrate_dense(frame%frames(ik), vdensity, vgradient, vtau, matrix, &
                                                  projector_operator=projected, kinetic=kinetic, &
                                                  orbital_fields=orbital_fields)
         all_k(:, :, ik) = matrix
      END DO
      CALL qs_upf_inverse_kpoints_distribute(frame, all_k, operators)
      IF (PRESENT(dense)) CALL MOVE_ALLOC(all_k, dense)
   END SUBROUTINE qs_upf_inverse_kpoints_integrate

! **************************************************************************************************
!> \brief Build each inverse metric with an explicit choice of original projector metric.
!> \param frame ...
!> \param operators New owned local CFM metrics.
!> \param dense Optional replicated global metrics.
!> \param supplied_q Select supplied PP_Q; default uses the original Fourier-Q radial integral.
!>        A supplied-q defect is retained and never fitted or rescaled.
!> \param orbital_fields Include the soft-orbital metric. False returns only the projector metric.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_metric(frame, operators, dense, supplied_q, orbital_fields)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: operators(:)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: dense(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: supplied_q, orbital_fields

      COMPLEX(dp), ALLOCATABLE                           :: all_k(:, :, :)

      CALL qs_upf_inverse_kpoints_metric_dense(frame, all_k, supplied_q, orbital_fields)
      CALL qs_upf_inverse_kpoints_distribute(frame, all_k, operators)
      IF (PRESENT(dense)) CALL MOVE_ALLOC(all_k, dense)
   END SUBROUTINE qs_upf_inverse_kpoints_metric

! **************************************************************************************************
!> \brief Physical Bloch metrics between independent Gaussian bases with the same reconstruction.
!>        Full contributions have no mesh weights. Mixed ADMM overlaps retain their distinct
!>        column basis and can be reduced with the matching right_map of kpoint_star_operator.
!> \param frame Native row basis and original projector ordering.
!> \param dense New full-contribution matrices, including the original projector metric.
!> \param supplied_q Select supplied PP_Q instead of the original Fourier-Q radial integral.
!> \param orbital_fields Include the soft-orbital overlap, true by default.
!> \param right_frame Optional independent column basis on the same live physical Bloch mesh.
!> \param response Optional joint geometry response, in the same full-contribution order.
!> \param atom_response Cartesian atom motion, required with response.
!> \param cell_response Physical-cell motion. Grid fractions and image membership stay fixed.
!> \param reduced_k_response Reduced-vector motion for every full contribution, required with response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_metric_dense(frame, dense, supplied_q, orbital_fields, right_frame, response, &
                                                  atom_response, cell_response, reduced_k_response)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         TARGET                                          :: frame
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: dense(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: supplied_q, orbital_fields
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN), &
         OPTIONAL                                        :: right_frame
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: matrix(:, :), matrix_response(:, :)
      COMPLEX(dp), POINTER                               :: projector_metric(:, :)
      INTEGER                                            :: ik, info, nr
      LOGICAL                                            :: geometry, use_supplied, valid
      REAL(dp)                                           :: cell_inverse(3, 3), strain(3, 3)
      REAL(dp), ALLOCATABLE                              :: point_response(:, :), weights_response(:)

      CALL check_live(frame)
      nr = frame%nao
      IF (PRESENT(right_frame)) THEN
         CALL check_live(right_frame)
         CPASSERT(ASSOCIATED(frame%kpoints, right_frame%kpoints))
         CPASSERT(SIZE(frame%frames) == SIZE(right_frame%frames))
         CPASSERT(ALL(frame%reduced_k == right_frame%reduced_k))
         CPASSERT(ALL(frame%weights == right_frame%weights))
         nr = right_frame%nao
      END IF
      use_supplied = .FALSE.
      IF (PRESENT(supplied_q)) use_supplied = supplied_q
      ALLOCATE (dense(frame%nao, nr, SIZE(frame%weights)))
      geometry = PRESENT(response) .OR. PRESENT(atom_response) .OR. &
                 PRESENT(cell_response) .OR. PRESENT(reduced_k_response)
      IF (geometry) THEN
         valid = PRESENT(response) .AND. PRESENT(atom_response) .AND. &
                 PRESENT(cell_response) .AND. PRESENT(reduced_k_response)
         CPASSERT(valid)
         valid = ALL(SHAPE(atom_response) == SHAPE(frame%frames(1)%ao%positions))
         CPASSERT(valid)
         valid = ALL(SHAPE(reduced_k_response) == SHAPE(frame%reduced_k))
         CPASSERT(valid)
         cell_inverse = frame%frames(1)%ao%cell
         CALL invmat(cell_inverse, info)
         CPASSERT(info == 0)
         strain = MATMUL(cell_response, cell_inverse)
         ALLOCATE (point_response(3, SIZE(frame%frames(1)%ao%weights)), &
                   weights_response(SIZE(frame%frames(1)%ao%weights)), &
                   response(frame%nao, nr, SIZE(frame%weights)))
         point_response(:, :) = MATMUL(strain, frame%frames(1)%ao%points)
         weights_response(:) = (strain(1, 1) + strain(2, 2) + strain(3, 3))*frame%frames(1)%ao%weights
      END IF
      DO ik = 1, SIZE(frame%weights)
         projector_metric => frame%frames(ik)%ao%radial_q
         IF (use_supplied) projector_metric => frame%frames(ik)%ao%q
         IF (geometry) THEN
            IF (PRESENT(right_frame)) THEN
               CALL qs_upf_inverse_grid_metric_dense(frame%frames(ik), projector_metric, matrix, orbital_fields, &
                                                     right_frame%frames(ik), matrix_response, atom_response, cell_response, &
                                                     reduced_k_response(:, ik), point_response, weights_response)
            ELSE
               CALL qs_upf_inverse_grid_metric_dense(frame%frames(ik), projector_metric, matrix, orbital_fields, &
                                                     response=matrix_response, atom_response=atom_response, &
                                                     cell_response=cell_response, reduced_k_response=reduced_k_response(:, ik), &
                                                     point_response=point_response, weights_response=weights_response)
            END IF
            response(:, :, ik) = matrix_response
         ELSE IF (PRESENT(right_frame)) THEN
            CALL qs_upf_inverse_grid_metric_dense(frame%frames(ik), projector_metric, matrix, orbital_fields, &
                                                  right_frame=right_frame%frames(ik))
         ELSE
            CALL qs_upf_inverse_grid_metric_dense(frame%frames(ik), projector_metric, matrix, orbital_fields)
         END IF
         dense(:, :, ik) = matrix
      END DO
   END SUBROUTINE qs_upf_inverse_kpoints_metric_dense

! **************************************************************************************************
!> \brief Deliver full complex Bloch operators directly in the owning group's BLACS layout.
!>        No phase sum over truncated real-space images or imaginary-part projection occurs.
!>        Auxiliary matrices use folded-atom coordinates, adjoint to the native density gather.
!> \param frame ...
!> \param dense Replicated global-k operators, unchanged.
!> \param operators New owned local group matrices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_distribute(frame, dense, operators)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: operators(:)

      COMPLEX(dp), ALLOCATABLE                           :: native(:, :, :), reduced(:, :, :)
      INTEGER                                            :: col, ik, local, row
      TYPE(cp_fm_struct_type), POINTER                   :: layout
      TYPE(kpoint_env_type), POINTER                     :: environments(:)

      CALL check_live(frame)
      CALL native_environments(frame, environments)
      CPASSERT(ALL(SHAPE(dense) == [frame%nao, frame%nao, SIZE(frame%weights)]))
      CALL kpoint_star_operator(frame%star, dense, reduced)
      IF (frame%star%for_aux_fit) THEN
         CALL qs_upf_inverse_kpoints_native_operator(frame, reduced, native)
         CALL MOVE_ALLOC(native, reduced)
      END IF
      ALLOCATE (operators(SIZE(environments)))
      DO local = 1, SIZE(operators)
         ik = frame%kp_range(1) + local - 1
         layout => environments(local)%density_struct
         CPASSERT(ASSOCIATED(layout))
         CPASSERT(layout%nrow_global == frame%nao)
         CPASSERT(layout%ncol_global == frame%nao)
         CPASSERT(ASSOCIATED(layout%para_env, frame%kpoints%para_env_kp))
         CALL cp_cfm_create(operators(local), layout)
         operators(local)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
         DO col = 1, SIZE(layout%col_indices)
            DO row = 1, SIZE(layout%row_indices)
               operators(local)%local_data(row, col) = reduced(layout%row_indices(row), layout%col_indices(col), ik)
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_kpoints_distribute

! **************************************************************************************************
!> \brief Release complex group outputs, including their retained FM structures.
!> \param operators ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_kpoints_release_operators(operators)
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(INOUT)      :: operators(:)

      INTEGER                                            :: local

      IF (.NOT. ALLOCATED(operators)) RETURN
      DO local = 1, SIZE(operators)
         CALL cp_cfm_release(operators(local))
      END DO
      DEALLOCATE (operators)
   END SUBROUTINE qs_upf_inverse_kpoints_release_operators

! **************************************************************************************************
!> \brief Borrow the native group matrices for the selected Gaussian basis role.
!> \param frame Prepared primary or auxiliary inverse fields.
!> \param environments Native owners, without allocation or a primary-basis fallback.
! **************************************************************************************************
   SUBROUTINE native_environments(frame, environments)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame
      TYPE(kpoint_env_type), INTENT(OUT), POINTER        :: environments(:)

      CPASSERT(ASSOCIATED(frame%kpoints))
      IF (frame%star%for_aux_fit) THEN
         environments => frame%kpoints%kp_aux_env
      ELSE
         environments => frame%kpoints%kp_env
      END IF
      CPASSERT(ASSOCIATED(environments))
   END SUBROUTINE native_environments

! **************************************************************************************************
!> \brief Verify the borrowed native group distribution and fixed Bloch mesh.
!> \param frame ...
! **************************************************************************************************
   SUBROUTINE check_live(frame)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: frame

      INTEGER                                            :: ik, is, link, nlocal
      LOGICAL                                            :: valid
      TYPE(kpoint_env_type), POINTER                     :: environments(:)

      CPASSERT(ASSOCIATED(frame%kpoints))
      CPASSERT(ALLOCATED(frame%frames))
      CPASSERT(ALLOCATED(frame%native_cell_shifts))
      CPASSERT(SIZE(frame%native_cell_shifts, 1) == 3)
      CPASSERT(ASSOCIATED(frame%star%kpoints, frame%kpoints))
      CPASSERT(frame%kpoints%nkp == MAXVAL(frame%star%representative))
      CPASSERT(ALL(frame%kpoints%kp_range == frame%kp_range))
      CPASSERT(ALL(frame%star%vectors == frame%reduced_k))
      CPASSERT(ALL(frame%star%weights == frame%weights))
      DO link = 1, SIZE(frame%weights)
         ik = frame%star%representative(link)
         is = frame%star%operation(link)
         valid = frame%weights(link) == frame%kpoints%wkp(ik)*frame%star%relative_weights(link)
         CPASSERT(valid)
         IF (is == 0) THEN
            CPASSERT(ALL(frame%kpoints%xkp(:, ik) == frame%reduced_k(:, link)))
         ELSE
            valid = ALL(frame%kpoints%kp_sym(ik)%kpoint_sym%xkp(:, is) == frame%reduced_k(:, link))
            CPASSERT(valid)
         END IF
      END DO
      nlocal = MAX(0, frame%kp_range(2) - frame%kp_range(1) + 1)
      CALL native_environments(frame, environments)
      CPASSERT(SIZE(environments) == nlocal)
   END SUBROUTINE check_live
END MODULE qs_upf_inverse_kpoints

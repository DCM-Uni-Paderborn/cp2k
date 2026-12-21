!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Inverse USPP point fields in the actual Quickstep atom/AO and magnetic-projector order.
!>        Point rows are distributed; full AO/projector columns are replicated in this adapter.
! **************************************************************************************************
MODULE qs_upf_inverse
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_periodic
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi
   USE message_passing,                 ONLY: mp_comm_type
   USE orbital_pointers,                ONLY: indco,&
                                              nco,&
                                              ncoset
   USE orbital_transformation_matrices, ONLY: orbtramat
   USE particle_types,                  ONLY: particle_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_atom_angular_average
   USE qs_upf_inverse_lattice,          ONLY: qs_upf_inverse_centered_pairs,&
                                              qs_upf_inverse_cross_kinetic
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_type
   USE qs_uspp_types,                   ONLY: qs_uspp_type
   USE upf_inverse,                     ONLY: &
        upf_inverse_atomic_difference_init, upf_inverse_atomic_init, upf_inverse_atomic_residual, &
        upf_inverse_basis, upf_inverse_basis_response, upf_inverse_fields_init, upf_inverse_init, &
        upf_inverse_operator_response, upf_inverse_project, upf_inverse_project_adjoint, &
        upf_inverse_project_response
   USE upf_inverse_exchange,            ONLY: upf_inverse_exchange_block,&
                                              upf_inverse_exchange_contract,&
                                              upf_inverse_exchange_response
   USE upf_inverse_quadrature,          ONLY: upf_inverse_pair,&
                                              upf_inverse_pair_response
   USE upf_projector_integrals,         ONLY: qs_upf_inverse_atomic_overlap => upf_projector_gaussian_overlap,&
                                              upf_projector_init,&
                                              upf_projector_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_periodic
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   INTEGER(KIND=int_8), PARAMETER :: max_point_field_bytes = 128_int_8*1024*1024

   PUBLIC :: qs_upf_inverse_type, qs_upf_inverse_prepare, qs_upf_inverse_from_ks
   PUBLIC :: qs_upf_inverse_response, qs_upf_inverse_release, qs_upf_inverse_split_basis
   PUBLIC :: qs_upf_inverse_projection_adjoint, qs_upf_inverse_projection_contract
   PUBLIC :: qs_upf_inverse_evaluate, qs_upf_inverse_center_fields
   PUBLIC :: qs_upf_inverse_atomic_overlap
   PUBLIC :: qs_upf_inverse_atomic_operators
   PUBLIC :: qs_upf_inverse_soft_projectors
   PUBLIC :: qs_upf_inverse_transition, qs_upf_inverse_transition_response
   PUBLIC :: qs_upf_inverse_exchange_pair, qs_upf_inverse_exchange_pair_response
   PUBLIC :: qs_upf_inverse_block_size
   PUBLIC :: max_point_field_bytes

CONTAINS

! **************************************************************************************************
!> \brief Original beta bras against the soft Gaussian columns, using the defining integration rule.
!>        Evaluate B-C*W. Around the independently re-solved W0=K^-1*B, the equivalent form
!>        W0-C*(W-W0) avoids cancellation. No projection residual or response is discarded.
!>        The general inverse retains its defining K=I+C quadrature. The atom-local form uses
!>        original radial beta-Delta products and analytic Gaussian overlaps, with NC cross terms.
!>        A modified W leaves its actual projection residual and its response explicit.
!> \param frame Original inverse map, defining points, held images, and projector ordering.
!> \param kinds Original scalar UPF datasets and native Gaussian bases.
!> \param projection New original soft-projector amplitudes, in frame row and AO order.
!> \param response Optional new joint response of those amplitudes.
!> \param coefficients_response Required with response, complete defining derivative of W.
!> \param point_response Required for a general-inverse response, motion of the defining points.
!> \param atom_response Required with response, motion of all physical centers.
!> \param cell_response Required with response, motion of the fixed image lattice.
!> \param reduced_k_response Required with response, reduced Bloch-vector motion.
!> \param weights_response Required for a general-inverse response, defining quadrature response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_soft_projectors(frame, kinds, projection, response, coefficients_response, &
                                             point_response, atom_response, cell_response, reduced_k_response, &
                                             weights_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      COMPLEX(dp), INTENT(OUT)                           :: projection(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL :: point_response(:, :), atom_response(:, :), &
         cell_response(3, 3), reduced_k_response(3), weights_response(:)

      COMPLEX(dp), ALLOCATABLE :: coupling(:, :), db(:, :), dc(:, :), deviation(:, :), &
         nc_response(:, :), nc_values(:, :), overlaps(:, :), reference(:, :), &
         reference_response(:, :)
      INTEGER                                            :: atom, basis_atom, center, column, first, &
                                                            kind, last, n, np, nr, p, q, row
      TYPE(upf_projector_type), ALLOCATABLE              :: original(:)

      np = SIZE(frame%coefficients, 1)
      n = SIZE(frame%coefficients, 2)
      CPASSERT(ALL(SHAPE(projection) == [np, n]))
      IF (PRESENT(response)) THEN
         CPASSERT(ALL(SHAPE(response) == [np, n]))
         CPASSERT(PRESENT(coefficients_response))
         CPASSERT(ALL(SHAPE(coefficients_response) == [np, n]))
         CPASSERT(PRESENT(atom_response))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         CPASSERT(PRESENT(cell_response))
         CPASSERT(PRESENT(reduced_k_response))
      END IF
      IF (.NOT. frame%atom_local) THEN
         ALLOCATE (coupling(np, np), overlaps(np, n))
         IF (PRESENT(response)) THEN
            CPASSERT(PRESENT(point_response))
            CPASSERT(PRESENT(weights_response))
            CPASSERT(ALL(SHAPE(point_response) == SHAPE(frame%points)))
            CPASSERT(SIZE(weights_response) == SIZE(frame%weights))
            ALLOCATE (dc(np, np), db(np, n))
            CALL defining_pairs(frame, coupling, overlaps, dc, db, point_response, atom_response, &
                                cell_response, reduced_k_response, weights_response)
         ELSE
            CALL defining_pairs(frame, coupling, overlaps)
         END IF
         IF (frame%fields_stored .AND. .NOT. ALLOCATED(frame%defining_atom_grids)) THEN
            CALL upf_inverse_pair(frame%beta, frame%delta, frame%weights, coupling, frame%point_comm)
            CALL upf_inverse_pair(frame%beta, frame%gaussian, frame%weights, overlaps, frame%point_comm)
         END IF
         ALLOCATE (reference(np, n), deviation(np, n))
         CALL upf_inverse_project(frame%inverse, overlaps, reference)
         deviation(:, :) = frame%coefficients - reference
         projection = reference - MATMUL(coupling, deviation)
         IF (PRESENT(response)) THEN
            ALLOCATE (reference_response(np, n))
            CALL upf_inverse_project_response(frame%inverse, reference, db, dc, reference_response)
            response = reference_response - MATMUL(dc, deviation) - &
                       MATMUL(coupling, coefficients_response - reference_response)
         END IF
         RETURN
      END IF
      ALLOCATE (original(SIZE(kinds)))
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         atom = frame%center_atoms(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         IF (original(kind)%nproj == 0) THEN
            CALL upf_projector_init(kinds(kind)%sgp_potential%upf_data, &
                                    frame%atomic_cache(kind)%hard%degree, original(kind))
         END IF
         DO basis_atom = 1, SIZE(frame%bases)
            p = frame%ao_first(basis_atom)
            q = frame%ao_last(basis_atom)
            IF (PRESENT(response)) THEN
               CALL qs_upf_inverse_atomic_overlap(frame%bases(basis_atom)%gto_basis_set, original(kind), &
                                                  frame%positions(:, atom), frame%positions(:, basis_atom), &
                                                  frame%cell, frame%images, frame%reduced_k, projection(first:last, p:q), &
                                                  response(first:last, p:q), atom_response(:, atom), &
                                                  atom_response(:, basis_atom), cell_response, reduced_k_response)
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(basis_atom)%gto_basis_set, original(kind), &
                                                  frame%positions(:, atom), frame%positions(:, basis_atom), &
                                                  frame%cell, frame%images, frame%reduced_k, projection(first:last, p:q))
            END IF
         END DO
         IF (frame%direct) CYCLE
         IF (frame%nc_kinds(kind)) CYCLE
         ASSOCIATE (difference => frame%atomic_cache(kind)%difference, pot => kinds(kind)%sgp_potential%upf_data)
            nr = SIZE(difference%r)
            ALLOCATE (coupling(last - first + 1, last - first + 1), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
            DO column = 1, difference%nproj
               q = difference%radial_index(column)
               DO row = 1, original(kind)%nproj
                  IF (original(kind)%angular_index(row) /= difference%angular_index(column)) CYCLE
                  p = original(kind)%radial_index(row)
                  coupling(row, column) = CMPLX(SUM(pot%beta(:nr, p)*difference%weighted_beta(:, q)), 0.0_dp, dp)
               END DO
            END DO
         END ASSOCIATE
         projection(first:last, :) = projection(first:last, :) - MATMUL(coupling, frame%coefficients(first:last, :))
         IF (PRESENT(response)) THEN
            response(first:last, :) = response(first:last, :) - MATMUL(coupling, coefficients_response(first:last, :))
         END IF
         DEALLOCATE (coupling)
      END DO
      IF (frame%direct) RETURN
      IF (.NOT. ANY(frame%nc_kinds)) RETURN
      ! The NC contraction needs the defining active W, including when B-C*W differs from W.
      ALLOCATE (nc_values, SOURCE=frame%coefficients)
      IF (PRESENT(response)) ALLOCATE (nc_response, SOURCE=coefficients_response)
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         IF (.NOT. frame%nc_kinds(kind)) CYCLE
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         nc_values(first:last, :) = projection(first:last, :)
         IF (PRESENT(response)) nc_response(first:last, :) = response(first:last, :)
      END DO
      IF (PRESENT(response)) THEN
         CALL nc_projector_correction(frame, nc_values, nc_response, atom_response, cell_response, reduced_k_response)
      ELSE
         CALL nc_projector_correction(frame, nc_values)
      END IF
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         IF (.NOT. frame%nc_kinds(kind)) CYCLE
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         projection(first:last, :) = nc_values(first:last, :)
         IF (PRESENT(response)) response(first:last, :) = nc_response(first:last, :)
      END DO
   END SUBROUTINE qs_upf_inverse_soft_projectors

! **************************************************************************************************
!> \brief Read native geometry, ORB bases and original USPP operators from a prepared KS environment.
!>        Does not select an input METHOD or replace the reference SCF's soft-orbital state.
!> \param ks_env Live Quickstep KS environment with prepared USPP state.
!> \param points Local Cartesian quadrature points, indexed (axis,point).
!> \param weights Matching local measure; each point occurs once in comm.
!> \param images Explicit image set, fixed during a geometry response.
!> \param reduced_k Reduced Bloch vector for this frame.
!> \param comm Communicator distributing point rows, not a replicated AO process dimension.
!> \param frame New owned fields; native basis pointers remain borrowed from ks_env.
!> \param info Zero on success, otherwise the inverse-factorization status.
!> \param atom_local Optional nonoverlapping one-center inverse; the general reference is the default.
!> \param direct Use original projectors and soft orbitals without reconstruction.
!> \param store_fields Override the bounded default cache for dense reference or streamed evaluation.
!> \param basis_type Native basis role, ORB by default. Auxiliary bases retain independent AO columns.
!> \param center_rotations Fixed reference group for the atom-centered integrals.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_from_ks(ks_env, points, weights, images, reduced_k, comm, frame, info, atom_local, direct, &
                                     store_fields, basis_type, center_rotations)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      INTEGER, INTENT(IN)                                :: images(:, :)
      REAL(dp), INTENT(IN)                               :: reduced_k(3)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_type), INTENT(OUT)             :: frame
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct, store_fields
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: basis_type
      REAL(dp), INTENT(IN), OPTIONAL                     :: center_rotations(:, :, :)

      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_uspp_type), POINTER                        :: uspp
      TYPE(qs_uspp_type), TARGET                         :: nc_context

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=particles, cell=cell, uspp=uspp)
      CPASSERT(ASSOCIATED(kinds) .AND. ASSOCIATED(particles) .AND. ASSOCIATED(cell))
      IF (.NOT. ASSOCIATED(uspp)) THEN
         ! Pure NC-UPF has no native ultrasoft environment and has identity reconstruction.
         ALLOCATE (nc_context%center_atoms(0), nc_context%center_kinds(0))
         uspp => nc_context
      END IF
      CALL qs_upf_inverse_prepare(kinds, particles, cell, uspp, points, weights, images, reduced_k, &
                                  comm, frame, info, atom_local, direct, store_fields, basis_type, &
                                  centered_projection=.TRUE., center_rotations=center_rotations)
   END SUBROUTINE qs_upf_inverse_from_ks

! **************************************************************************************************
!> \brief Build the full inverse from native Quickstep basis columns and original radial fields.
!>        Ghost atoms retain their Gaussian columns. NC projectors have zero reconstruction
!>        and act on the same inverse soft fields, including coupling to USPP centers.
!>        Missing original full-wave pairs are rejected by the radial importer.
!> \param kinds Native Quickstep kinds; ORB bases and potential data are not modified.
!> \param particles Native atom order, also used for AO matrix blocks.
!> \param cell Native cell and periodicity flags.
!> \param uspp Prepared center selection and native magnetic augmentation operators.
!> \param points ...
!> \param weights ...
!> \param images ...
!> \param reduced_k ...
!> \param comm ...
!> \param frame ...
!> \param info ...
!> \param atom_local Optional nonoverlapping one-center inverse. Status -2 reports overlapping support.
!> \param direct Use original projectors and soft orbitals without reconstruction.
!> \param store_fields Override the bounded default cache for dense reference or streamed evaluation.
!> \param basis_type Native basis role, ORB by default. Potential and projector data are unchanged.
!> \param centered_projection Define the coupled inverse on the native atom grids.
!> \param center_rotations Fixed reference group for the atom-centered integrals.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_prepare(kinds, particles, cell, uspp, points, weights, images, reduced_k, &
                                     comm, frame, info, atom_local, direct, store_fields, basis_type, &
                                     centered_projection, center_rotations)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(particle_type), INTENT(IN)                    :: particles(:)
      TYPE(cell_type), INTENT(IN)                        :: cell
      TYPE(qs_uspp_type), INTENT(IN)                     :: uspp
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      INTEGER, INTENT(IN)                                :: images(:, :)
      REAL(dp), INTENT(IN)                               :: reduced_k(3)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      TYPE(qs_upf_inverse_type), INTENT(OUT)             :: frame
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct, store_fields
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: basis_type
      LOGICAL, INTENT(IN), OPTIONAL                      :: centered_projection
      REAL(dp), INTENT(IN), OPTIONAL                     :: center_rotations(:, :, :)

      CHARACTER(LEN=16)                                  :: role
      COMPLEX(dp), ALLOCATABLE                           :: coupling(:, :), overlaps(:, :)
      INTEGER                                            :: atom, axis, center, degree, first, &
                                                            ikind, last, nao, ncenter, nfield, &
                                                            npoint, nproj, p, q
      LOGICAL                                            :: use_atomic
      TYPE(gto_basis_set_type), POINTER                  :: basis
      LOGICAL                                            :: nc_kind(SIZE(kinds))

      CPASSERT(SIZE(points, 1) == 3 .AND. SIZE(points, 2) == SIZE(weights))
      CPASSERT(SIZE(images, 1) == 3 .AND. SIZE(images, 2) > 0)
      use_atomic = .FALSE.
      role = 'ORB'
      IF (PRESENT(basis_type)) role = basis_type
      IF (PRESENT(atom_local)) use_atomic = atom_local
      IF (PRESENT(direct)) frame%direct = direct
      IF (PRESENT(store_fields)) frame%fields_stored = store_fields
      IF (frame%direct) use_atomic = .TRUE.
      IF (PRESENT(center_rotations)) ALLOCATE (frame%center_rotations, SOURCE=center_rotations)
      IF (PRESENT(centered_projection) .AND. .NOT. use_atomic) THEN
         IF (centered_projection) ALLOCATE (frame%defining_atom_grids(SIZE(kinds)))
      END IF
      info = 0
      frame%periodicity = cell%perd
      DO axis = 1, 3
         IF (cell%perd(axis) == 0) THEN
            CPASSERT(ALL(images(axis, :) == 0))
            CPASSERT(reduced_k(axis) == 0.0_dp)
         END IF
      END DO
      npoint = SIZE(weights)
      frame%point_comm = comm
      frame%cell = cell%hmat
      frame%reduced_k = reduced_k
      ALLOCATE (frame%points, SOURCE=points)
      ALLOCATE (frame%weights, SOURCE=weights)
      ALLOCATE (frame%images, SOURCE=images)
      ALLOCATE (frame%positions(3, SIZE(particles)), frame%bases(SIZE(particles)), &
                frame%ao_first(SIZE(particles)), frame%ao_last(SIZE(particles)))
      nao = 0
      degree = 0
      DO atom = 1, SIZE(particles)
         CPASSERT(ASSOCIATED(particles(atom)%atomic_kind))
         ikind = particles(atom)%atomic_kind%kind_number
         CPASSERT(ikind >= 1 .AND. ikind <= SIZE(kinds))
         CALL get_qs_kind(kinds(ikind), basis_set=basis, basis_type=TRIM(role))
         CPASSERT(ASSOCIATED(basis))
         degree = MAX(degree, MAXVAL(basis%lmax) + 3)
         frame%bases(atom)%gto_basis_set => basis
         frame%ao_first(atom) = nao + 1
         nao = nao + basis%nsgf
         frame%ao_last(atom) = nao
         frame%positions(:, atom) = particles(atom)%r
      END DO
      nc_kind = .FALSE.
      DO ikind = 1, SIZE(kinds)
         IF (kinds(ikind)%ghost) CYCLE
         IF (.NOT. ASSOCIATED(kinds(ikind)%sgp_potential)) CYCLE
         IF (.NOT. ALLOCATED(kinds(ikind)%sgp_potential%upf_data)) CYCLE
         ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
            nc_kind(ikind) = TRIM(pot%pseudo_type) == "NC" .AND. &
                             .NOT. pot%is_ultrasoft .AND. .NOT. pot%is_paw .AND. pot%number_of_proj > 0
         END ASSOCIATE
      END DO
      ALLOCATE (frame%nc_kinds, SOURCE=nc_kind)
      ncenter = SIZE(uspp%center_atoms)
      DO atom = 1, SIZE(particles)
         IF (nc_kind(particles(atom)%atomic_kind%kind_number)) ncenter = ncenter + 1
      END DO
      ! Local NC potentials have no projector centers and retain identity reconstruction.
      ALLOCATE (frame%center_atoms(ncenter), frame%center_kinds(ncenter))
      frame%center_atoms(:SIZE(uspp%center_atoms)) = uspp%center_atoms
      frame%center_kinds(:SIZE(uspp%center_atoms)) = uspp%center_kinds
      center = SIZE(uspp%center_atoms)
      DO atom = 1, SIZE(particles)
         ikind = particles(atom)%atomic_kind%kind_number
         IF (.NOT. nc_kind(ikind)) CYCLE
         center = center + 1
         frame%center_atoms(center) = atom
         frame%center_kinds(center) = ikind
      END DO
      ALLOCATE (frame%projector_first(ncenter), frame%projector_last(ncenter), &
                frame%beta_cache(SIZE(kinds)), frame%delta_cache(SIZE(kinds)))
      IF (use_atomic .OR. role == 'ORB') THEN
         ALLOCATE (frame%atomic_cache(SIZE(kinds)))
      END IF
      nproj = 0
      DO center = 1, ncenter
         ikind = frame%center_kinds(center)
         atom = frame%center_atoms(center)
         CPASSERT(.NOT. kinds(ikind)%ghost)
         CPASSERT(particles(atom)%atomic_kind%kind_number == ikind)
         IF (frame%beta_cache(ikind)%nproj == 0) THEN
            IF (ALLOCATED(frame%defining_atom_grids)) THEN
               ASSOCIATE (rule => frame%defining_atom_grids(ikind))
                  CALL get_qs_kind(kinds(ikind), grid_atom=rule%grid)
                  CALL upf_projector_init(kinds(ikind)%sgp_potential%upf_data, degree, rule%projectors)
                  CALL upf_inverse_fields_init(kinds(ikind)%sgp_potential%upf_data, frame%beta_cache(ikind), &
                                               frame%delta_cache(ikind), home_coupling=rule%home_coupling)
                  IF (PRESENT(center_rotations)) THEN
                     CALL qs_upf_atom_angular_average(rule%grid, center_rotations, rule%directions, rule%angular_weights)
                  END IF
               END ASSOCIATE
            ELSE
               CALL upf_inverse_fields_init(kinds(ikind)%sgp_potential%upf_data, &
                                            frame%beta_cache(ikind), frame%delta_cache(ikind), frame%direct)
            END IF
            IF (use_atomic) THEN
               CALL upf_inverse_atomic_init(kinds(ikind)%sgp_potential%upf_data, degree, &
                                            frame%atomic_cache(ikind), info, frame%direct)
               IF (info /= 0) RETURN
            ELSE IF (ALLOCATED(frame%atomic_cache) .AND. frame%delta_cache(ikind)%radius > 0.0_dp) THEN
               CALL upf_inverse_atomic_difference_init(kinds(ikind)%sgp_potential%upf_data, degree, frame%atomic_cache(ikind))
            END IF
         END IF
         p = kinds(ikind)%sgp_potential%upf_projectors%nproj
         CPASSERT(frame%beta_cache(ikind)%nproj == p)
         frame%projector_first(center) = nproj + 1
         nproj = nproj + frame%beta_cache(ikind)%nproj
         frame%projector_last(center) = nproj
      END DO
      IF (.NOT. PRESENT(store_fields)) THEN
         frame%fields_stored = 16_int_8*INT(npoint, int_8)*(8_int_8*nao + 5_int_8*nproj) <= max_point_field_bytes
      END IF
      ! Every point owner must choose the same defining-response collective sequence.
      nfield = 0
      IF (frame%fields_stored) nfield = 1
      CALL comm%min(nfield)
      frame%fields_stored = nfield == 1
      nfield = 0
      IF (frame%fields_stored) nfield = npoint
      ALLOCATE (frame%gaussian(nfield, nao), frame%gaussian_gradient(nfield, nao, 3), &
                frame%soft(nfield, nao), frame%soft_gradient(nfield, nao, 3))
      IF (frame%fields_stored) THEN
         DO atom = 1, SIZE(particles)
            first = frame%ao_first(atom)
            last = frame%ao_last(atom)
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                            frame%cell, images, reduced_k, frame%gaussian(:, first:last), frame%gaussian_gradient(:, first:last, :))
         END DO
      END IF
      ALLOCATE (frame%beta(nfield, nproj), frame%delta(nfield, nproj), frame%delta_gradient(nfield, nproj, 3), &
                frame%q(nproj, nproj), frame%radial_q(nproj, nproj), frame%dion(nproj, nproj), frame%coefficients(nproj, nao))
      frame%q(:, :) = CMPLX(0.0_dp, 0.0_dp, dp)
      frame%radial_q(:, :) = CMPLX(0.0_dp, 0.0_dp, dp)
      frame%dion(:, :) = CMPLX(0.0_dp, 0.0_dp, dp)
      DO center = 1, ncenter
         ikind = frame%center_kinds(center)
         atom = frame%center_atoms(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         IF (.NOT. nc_kind(ikind)) frame%radial_q(first:last, first:last) = uspp%augmentation(ikind)%q
         ASSOCIATE (projectors => kinds(ikind)%sgp_potential%upf_projectors, &
                    pot => kinds(ikind)%sgp_potential%upf_data)
            IF (.NOT. nc_kind(ikind)) THEN
               DO q = 1, last - first + 1
                  DO p = 1, last - first + 1
                     IF (projectors%angular_index(p) /= projectors%angular_index(q)) CYCLE
                     frame%q(first + p - 1, first + q - 1) = pot%qij(projectors%radial_index(p), projectors%radial_index(q))
                  END DO
               END DO
            END IF
         END ASSOCIATE
         frame%dion(first:last, first:last) = kinds(ikind)%sgp_potential%upf_projectors%d
         IF (.NOT. frame%fields_stored) CYCLE
         CALL upf_radial_fields_periodic(frame%beta_cache(ikind), points, frame%positions(:, atom), &
                                         frame%cell, images, reduced_k, frame%beta(:, first:last))
         CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                  frame%cell, images, reduced_k, frame%delta(:, first:last), frame%delta_gradient(:, first:last, :))
      END DO
      IF (use_atomic) THEN
         IF (.NOT. frame%direct) CALL check_atomic_domains(frame, info)
         IF (info /= 0) RETURN
         CALL prepare_nc_coupling_grid(frame, kinds)
         ALLOCATE (overlaps(nproj, nao))
         CALL atomic_coefficients(frame, overlaps)
         frame%coefficients(:, :) = overlaps
         frame%atom_local = .TRUE.
      ELSE
         ALLOCATE (coupling(nproj, nproj), overlaps(nproj, nao))
         IF (frame%fields_stored .AND. .NOT. ALLOCATED(frame%defining_atom_grids)) THEN
            CALL upf_inverse_pair(frame%beta, frame%delta, weights, coupling, comm)
            CALL upf_inverse_pair(frame%beta, frame%gaussian, weights, overlaps, comm)
         ELSE
            CALL defining_pairs(frame, coupling, overlaps)
         END IF
         CALL upf_inverse_init(coupling, frame%inverse, info)
         IF (info /= 0) RETURN
         CALL upf_inverse_project(frame%inverse, overlaps, frame%coefficients)
      END IF
      IF (frame%fields_stored) THEN
         CALL upf_inverse_basis(frame%gaussian, frame%delta, frame%coefficients, frame%soft)
         DO axis = 1, 3
            CALL upf_inverse_basis(frame%gaussian_gradient(:, :, axis), frame%delta_gradient(:, :, axis), &
                                   frame%coefficients, frame%soft_gradient(:, :, axis))
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_prepare

! **************************************************************************************************
!> \brief Bound point-by-orbital work arrays, including values, gradients and their responses.
!>        At least one row is required even when one orbital row exceeds the work budget.
!> \param frame Native orbital and projector dimensions, independent of stored point fields.
!> \return Number of local rows per block. Ranks may have different numbers of blocks.
! **************************************************************************************************
   FUNCTION qs_upf_inverse_block_size(frame) RESULT(n)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER                                            :: n

      INTEGER(KIND=int_8)                                :: columns

      columns = SIZE(frame%coefficients, 1, KIND=int_8) + SIZE(frame%coefficients, 2, KIND=int_8)
      n = INT(MAX(1_int_8, MIN(4096_int_8, max_point_field_bytes/(16*24*MAX(1_int_8, columns)))))
   END FUNCTION qs_upf_inverse_block_size

! **************************************************************************************************
!> \brief Integrate the complete defining K-I and B in bounded point blocks, with optional response.
!>        Original points, weights, images and radial fields are retained. Reduce only after all
!>        local blocks, since distributed ranks need not own the same number of point rows.
!> \param frame Original defining quadrature and borrowed native Gaussian bases.
!> \param coupling Original beta-Delta integral, without the identity.
!> \param overlaps Original beta-Gaussian integral.
!> \param coupling_response Optional joint response, with all remaining response arguments.
!> \param overlaps_response Optional response of B.
!> \param point_response Cartesian motion of the original defining rows.
!> \param atom_response Cartesian motion of the native centers.
!> \param cell_response Physical-cell response.
!> \param reduced_k_response Reduced Bloch-vector response.
!> \param weights_response Response of the original integration weights.
! **************************************************************************************************
   SUBROUTINE defining_pairs(frame, coupling, overlaps, coupling_response, overlaps_response, &
                             point_response, atom_response, cell_response, reduced_k_response, weights_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coupling(:, :), overlaps(:, :), &
                                                            coupling_response(:, :), &
                                                            overlaps_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL :: point_response(:, :), atom_response(:, :), &
         cell_response(3, 3), reduced_k_response(3), weights_response(:)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), chi(:, :), dbeta(:, :), &
                                                            dchi(:, :), ddelta(:, :), delta(:, :), &
                                                            pair_b(:, :), pair_k(:, :)
      INTEGER                                            :: atom, block, center, first, hi, ikind, &
                                                            last, lo, m, nao, nproj
      LOGICAL                                            :: derivative, values

      values = PRESENT(coupling)
      CPASSERT(values .EQV. PRESENT(overlaps))
      derivative = PRESENT(coupling_response)
      CPASSERT(derivative .EQV. PRESENT(overlaps_response))
      CPASSERT(values .OR. derivative)
      IF (ALLOCATED(frame%defining_atom_grids)) THEN
         CALL qs_upf_inverse_centered_pairs(frame, coupling, overlaps, coupling_response, overlaps_response, &
                                            atom_response, cell_response, reduced_k_response)
         RETURN
      END IF
      IF (derivative) THEN
         CPASSERT(PRESENT(point_response) .AND. PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response))
         CPASSERT(PRESENT(reduced_k_response))
         CPASSERT(PRESENT(weights_response))
         coupling_response = CMPLX(0.0_dp, 0.0_dp, dp)
         overlaps_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      block = qs_upf_inverse_block_size(frame)
      ALLOCATE (beta(block, nproj), delta(block, nproj), chi(block, nao), pair_k(nproj, nproj), pair_b(nproj, nao))
      IF (derivative) ALLOCATE (dbeta(block, nproj), ddelta(block, nproj), dchi(block, nao))
      IF (values) THEN
         coupling = CMPLX(0.0_dp, 0.0_dp, dp)
         overlaps = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      DO lo = 1, SIZE(frame%weights), block
         hi = MIN(SIZE(frame%weights), lo + block - 1)
         m = hi - lo + 1
         DO atom = 1, SIZE(frame%bases)
            first = frame%ao_first(atom)
            last = frame%ao_last(atom)
            IF (derivative) THEN
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points(:, lo:hi), &
                                         frame%positions(:, atom), frame%cell, frame%images, frame%reduced_k, chi(:m, first:last), &
                                                   response=dchi(:m, first:last), point_response=point_response(:, lo:hi), &
                                                   center_response=atom_response(:, atom), cell_response=cell_response, &
                                                   reduced_k_response=reduced_k_response)
            ELSE
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points(:, lo:hi), &
                                           frame%positions(:, atom), frame%cell, frame%images, frame%reduced_k, chi(:m, first:last))
            END IF
         END DO
         DO center = 1, SIZE(frame%center_atoms)
            atom = frame%center_atoms(center)
            ikind = frame%center_kinds(center)
            first = frame%projector_first(center)
            last = frame%projector_last(center)
            IF (derivative) THEN
               CALL upf_radial_fields_periodic(frame%beta_cache(ikind), frame%points(:, lo:hi), frame%positions(:, atom), &
                                  frame%cell, frame%images, frame%reduced_k, beta(:m, first:last), response=dbeta(:m, first:last), &
                                               points_response=point_response(:, lo:hi), center_response=atom_response(:, atom), &
                                               cell_response=cell_response, reduced_k_response=reduced_k_response)
               CALL upf_radial_fields_periodic(frame%delta_cache(ikind), frame%points(:, lo:hi), frame%positions(:, atom), &
                                frame%cell, frame%images, frame%reduced_k, delta(:m, first:last), response=ddelta(:m, first:last), &
                                               points_response=point_response(:, lo:hi), center_response=atom_response(:, atom), &
                                               cell_response=cell_response, reduced_k_response=reduced_k_response)
            ELSE
               CALL upf_radial_fields_periodic(frame%beta_cache(ikind), frame%points(:, lo:hi), frame%positions(:, atom), &
                                               frame%cell, frame%images, frame%reduced_k, beta(:m, first:last))
               CALL upf_radial_fields_periodic(frame%delta_cache(ikind), frame%points(:, lo:hi), frame%positions(:, atom), &
                                               frame%cell, frame%images, frame%reduced_k, delta(:m, first:last))
            END IF
         END DO
         IF (values) THEN
            CALL upf_inverse_pair(beta(:m, :), delta(:m, :), frame%weights(lo:hi), pair_k)
            CALL upf_inverse_pair(beta(:m, :), chi(:m, :), frame%weights(lo:hi), pair_b)
            coupling(:, :) = coupling + pair_k
            overlaps(:, :) = overlaps + pair_b
         END IF
         IF (derivative) THEN
            CALL upf_inverse_pair_response(beta(:m, :), delta(:m, :), frame%weights(lo:hi), dbeta(:m, :), ddelta(:m, :), &
                                           weights_response(lo:hi), pair_k)
            CALL upf_inverse_pair_response(beta(:m, :), chi(:m, :), frame%weights(lo:hi), dbeta(:m, :), dchi(:m, :), &
                                           weights_response(lo:hi), pair_b)
            coupling_response(:, :) = coupling_response + pair_k
            overlaps_response(:, :) = overlaps_response + pair_b
         END IF
      END DO
      IF (values) THEN
         CALL frame%point_comm%sum(coupling)
         CALL frame%point_comm%sum(overlaps)
      END IF
      IF (derivative) THEN
         CALL frame%point_comm%sum(coupling_response)
         CALL frame%point_comm%sum(overlaps_response)
      END IF
   END SUBROUTINE defining_pairs

! **************************************************************************************************
!> \brief Reject cross-center beta-Delta and Delta-Delta support between reconstructing centers.
!> \param frame Original native centers, fields and explicitly supplied periodic images.
!> \param info Zero for nonoverlap, -2 otherwise. No overlap term is silently discarded.
! **************************************************************************************************
   SUBROUTINE check_atomic_domains(frame, info)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(OUT)                               :: info

      INTEGER                                            :: a, b, image, ka, kb
      REAL(dp)                                           :: displacement(3), ra, radius, rb

      info = 0
      DO a = 1, SIZE(frame%center_atoms)
         ka = frame%center_kinds(a)
         ra = frame%delta_cache(ka)%radius
         DO b = 1, SIZE(frame%center_atoms)
            kb = frame%center_kinds(b)
            rb = frame%delta_cache(kb)%radius
            IF (ra == 0.0_dp .AND. rb == 0.0_dp) CYCLE
            IF (ALLOCATED(frame%nc_kinds)) THEN
               ! An NC row has no reconstruction column. Its beta-Delta coupling
               ! is retained explicitly rather than entering the active atomic inverse.
               IF (frame%nc_kinds(ka) .OR. frame%nc_kinds(kb)) CYCLE
            END IF
            radius = ra + rb
            IF (rb > 0.0_dp) radius = MAX(radius, frame%beta_cache(ka)%radius + rb)
            IF (ra > 0.0_dp) radius = MAX(radius, ra + frame%beta_cache(kb)%radius)
            DO image = 1, SIZE(frame%images, 2)
               IF (a == b .AND. ALL(frame%images(:, image) == 0)) CYCLE
               displacement = frame%positions(:, frame%center_atoms(a)) - frame%positions(:, frame%center_atoms(b)) - &
                              MATMUL(frame%cell, REAL(frame%images(:, image), dp))
               IF (SUM(displacement**2) >= radius**2) CYCLE
               info = -2
               RETURN
            END DO
         END DO
      END DO
   END SUBROUTINE check_atomic_domains

! **************************************************************************************************
!> \brief Own the angular rule used by the finite NC beta-Delta integrals.
!>        The active difference uses its original weighted radial nodes. Shifted NC
!>        projectors use the same radial fields as the general inverse representation.
!> \param frame Prepared scalar kinds, projector mapping and fixed radial caches.
!> \param kinds Native requested atomic angular quadratures.
! **************************************************************************************************
   SUBROUTINE prepare_nc_coupling_grid(frame, kinds)
      TYPE(qs_upf_inverse_type), INTENT(INOUT)           :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)

      INTEGER                                            :: a, center, i, kind, l, lnc, m, p, &
                                                            powers(3), rule

      IF (frame%direct .OR. .NOT. ANY(frame%nc_kinds)) RETURN
      IF (ALL(frame%delta_cache%radius == 0.0_dp)) RETURN
      CALL init_lebedev_grids()
      lnc = -1
      DO kind = 1, SIZE(kinds)
         IF (frame%nc_kinds(kind)) lnc = MAX(lnc, frame%beta_cache(kind)%lmax)
      END DO
      ALLOCATE (frame%nc_coupling_grid(SIZE(kinds)))
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         IF (frame%delta_cache(kind)%radius == 0.0_dp) CYCLE
         IF (ALLOCATED(frame%nc_coupling_grid(kind)%directions)) CYCLE
         rule = MAX(get_number_of_lebedev_grid(n=kinds(kind)%ngrid_ang), &
                    get_number_of_lebedev_grid(l=frame%delta_cache(kind)%lmax + lnc + 1))
         ASSOCIATE (grid => frame%nc_coupling_grid(kind), radial => frame%atomic_cache(kind)%difference)
            ALLOCATE (grid%directions, SOURCE=lebedev_grid(rule)%r)
            ALLOCATE (grid%weighted_harmonics(SIZE(lebedev_grid(rule)%w), radial%nproj), SOURCE=0.0_dp)
            DO p = 1, radial%nproj
               l = radial%lbeta(radial%radial_index(p))
               m = radial%angular_index(p) - l*l
               DO a = 1, nco(l)
                  powers = indco(:, ncoset(l - 1) + a)
                  DO i = 1, SIZE(lebedev_grid(rule)%w)
                     grid%weighted_harmonics(i, p) = grid%weighted_harmonics(i, p) + &
                                                     orbtramat(l)%slm(m, a)*PRODUCT(grid%directions(:, i)**powers)
                  END DO
               END DO
               grid%weighted_harmonics(:, p) = fourpi*lebedev_grid(rule)%w*grid%weighted_harmonics(:, p)
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE prepare_nc_coupling_grid

! **************************************************************************************************
!> \brief Retain NC nonlocal projectors in an otherwise atom-local inverse.
!>        For active W_R and passive NC rows, W_N=B_N-C_NR*W_R with
!>        C_NR=<beta_N|Delta_R>. Differentiate the same compact atomic integral,
!>        including its moving center, physical images and Bloch phases.
!> \param frame Original geometry and owned active-center quadrature.
!> \param coefficients Atomic hard overlaps, with original NC overlaps on entry.
!> \param response Optional joint coefficient response, corrected in place.
!> \param atom_response Nuclear and Gaussian-center motion, required with response.
!> \param cell_response Cell-vector motion, required with response.
!> \param reduced_k_response Reduced Bloch-vector motion, required with response.
! **************************************************************************************************
   SUBROUTINE nc_projector_correction(frame, coefficients, response, atom_response, cell_response, reduced_k_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(INOUT)                         :: coefficients(:, :)
      COMPLEX(dp), INTENT(INOUT), OPTIONAL               :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), coupling(:, :), dbeta(:, :), &
                                                            dcoupling(:, :)
      INTEGER                                            :: active, atom, center, first, i, image, &
                                                            ir, j, kind, last, na, nang, nc_atom, &
                                                            nc_first, nc_kind, nc_last, nn
      INTEGER, ALLOCATABLE                               :: images(:, :), selected(:)
      LOGICAL, ALLOCATABLE                               :: intersects(:)
      REAL(dp)                                           :: displacement(3), radius
      REAL(dp), ALLOCATABLE                              :: point_response(:, :), points(:, :), &
                                                            weighted_delta(:, :)

      IF (.NOT. ALLOCATED(frame%nc_coupling_grid)) RETURN
      ALLOCATE (intersects(SIZE(frame%images, 2)))
      DO active = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(active)
         IF (.NOT. ALLOCATED(frame%nc_coupling_grid(kind)%directions)) CYCLE
         atom = frame%center_atoms(active)
         first = frame%projector_first(active)
         last = frame%projector_last(active)
         na = last - first + 1
         nang = SIZE(frame%nc_coupling_grid(kind)%directions, 2)
         ALLOCATE (points(3, nang), weighted_delta(nang, na))
         IF (PRESENT(response)) ALLOCATE (point_response(3, nang))
         DO center = 1, SIZE(frame%center_atoms)
            nc_kind = frame%center_kinds(center)
            IF (.NOT. frame%nc_kinds(nc_kind)) CYCLE
            nc_atom = frame%center_atoms(center)
            radius = frame%delta_cache(kind)%radius + frame%beta_cache(nc_kind)%radius
            DO image = 1, SIZE(frame%images, 2)
               displacement = frame%positions(:, atom) - frame%positions(:, nc_atom) - &
                              MATMUL(frame%cell, REAL(frame%images(:, image), dp))
               intersects(image) = SUM(displacement**2) < radius**2
            END DO
            IF (.NOT. ANY(intersects)) CYCLE
            ALLOCATE (selected, SOURCE=PACK([(i, i=1, SIZE(intersects))], intersects))
            ALLOCATE (images, SOURCE=frame%images(:, selected))
            DEALLOCATE (selected)
            nc_first = frame%projector_first(center)
            nc_last = frame%projector_last(center)
            nn = nc_last - nc_first + 1
            ALLOCATE (beta(nang, nn), coupling(nn, na), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
            IF (PRESENT(response)) ALLOCATE (dbeta(nang, nn), dcoupling(nn, na), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
            ASSOCIATE (grid => frame%nc_coupling_grid(kind), radial => frame%atomic_cache(kind)%difference)
               DO ir = 1, SIZE(radial%r)
                  IF (ALL(radial%weighted_beta(ir, :) == 0.0_dp)) CYCLE
                  DO i = 1, nang
                     points(:, i) = frame%positions(:, atom) + radial%r(ir)*grid%directions(:, i)
                  END DO
                  DO j = 1, na
                     weighted_delta(:, j) = grid%weighted_harmonics(:, j)*radial%weighted_beta(ir, radial%radial_index(j))
                  END DO
                  IF (PRESENT(response)) THEN
                     point_response(:, :) = SPREAD(atom_response(:, atom), 2, nang)
                     CALL upf_radial_fields_periodic(frame%beta_cache(nc_kind), points, frame%positions(:, nc_atom), &
                                                     frame%cell, images, frame%reduced_k, beta, response=dbeta, &
                                                     points_response=point_response, center_response=atom_response(:, nc_atom), &
                                                     cell_response=cell_response, reduced_k_response=reduced_k_response)
                     dcoupling(:, :) = dcoupling + MATMUL(CONJG(TRANSPOSE(dbeta)), weighted_delta)
                  ELSE
                     CALL upf_radial_fields_periodic(frame%beta_cache(nc_kind), points, frame%positions(:, nc_atom), &
                                                     frame%cell, images, frame%reduced_k, beta)
                  END IF
                  coupling(:, :) = coupling + MATMUL(CONJG(TRANSPOSE(beta)), weighted_delta)
               END DO
            END ASSOCIATE
            IF (PRESENT(response)) THEN
               response(nc_first:nc_last, :) = response(nc_first:nc_last, :) - &
                                               MATMUL(dcoupling, coefficients(first:last, :)) - &
                                               MATMUL(coupling, response(first:last, :))
               DEALLOCATE (dbeta, dcoupling)
            END IF
            coefficients(nc_first:nc_last, :) = coefficients(nc_first:nc_last, :) - &
                                                MATMUL(coupling, coefficients(first:last, :))
            DEALLOCATE (beta, coupling, images)
         END DO
         DEALLOCATE (points, weighted_delta)
         IF (ALLOCATED(point_response)) DEALLOCATE (point_response)
      END DO
   END SUBROUTINE nc_projector_correction

! **************************************************************************************************
!> \brief Native atom-local hard projector coefficients and their common geometry response.
!>        The active radial K is fixed. NC rows also retain their beta-Delta coupling
!>        and its response. No PW grid measure or additional collective enters W.
!> \param frame Prepared original kinds, Gaussian bases, centers and physical-cell images.
!> \param overlaps New hard projector bras against all Gaussian columns.
!> \param response Optional joint response, required with all three geometry arguments.
!> \param atom_response Optional nuclear and Gaussian-center motion in the native atom order.
!> \param cell_response Optional lattice motion.
!> \param reduced_k_response Optional reduced Bloch-vector motion.
! **************************************************************************************************
   SUBROUTINE atomic_coefficients(frame, overlaps, response, atom_response, cell_response, reduced_k_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(OUT)                           :: overlaps(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)

      INTEGER                                            :: atom, center, first, ikind, last, p, q
      LOGICAL                                            :: correct_nc, fixed_lattice

      CPASSERT(ALLOCATED(frame%atomic_cache))
      fixed_lattice = .FALSE.
      IF (PRESENT(response)) THEN
         CPASSERT(PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response) .AND. PRESENT(reduced_k_response))
         fixed_lattice = frame%atom_local .AND. ALL(cell_response == 0.0_dp) .AND. ALL(reduced_k_response == 0.0_dp)
         ! A rigid common translation leaves the prepared hard-projector coefficients unchanged.
         IF (fixed_lattice .AND. SIZE(atom_response, 2) > 0) THEN
            IF (ALL(atom_response == SPREAD(atom_response(:, 1), 2, SIZE(atom_response, 2)))) THEN
               CPASSERT(ALL(SHAPE(overlaps) == SHAPE(frame%coefficients)))
               overlaps(:, :) = frame%coefficients
               response = CMPLX(0.0_dp, 0.0_dp, dp)
               RETURN
            END IF
         END IF
      END IF
      DO center = 1, SIZE(frame%center_atoms)
         ikind = frame%center_kinds(center)
         atom = frame%center_atoms(center)
         p = frame%projector_first(center)
         q = frame%projector_last(center)
         correct_nc = .FALSE.
         IF (ALLOCATED(frame%nc_coupling_grid)) correct_nc = frame%nc_kinds(ikind)
         DO first = 1, SIZE(frame%bases)
            last = frame%ao_last(first)
            IF (PRESENT(response)) THEN
               ! NC rows coupled to the reconstruction still need the bare overlaps below.
               IF (fixed_lattice .AND. .NOT. correct_nc) THEN
                  IF (ALL(atom_response(:, atom) == atom_response(:, first))) THEN
                     overlaps(p:q, frame%ao_first(first):last) = frame%coefficients(p:q, frame%ao_first(first):last)
                     response(p:q, frame%ao_first(first):last) = CMPLX(0.0_dp, 0.0_dp, dp)
                     CYCLE
                  END IF
               END IF
               CALL qs_upf_inverse_atomic_overlap(frame%bases(first)%gto_basis_set, frame%atomic_cache(ikind)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, first), frame%cell, frame%images, &
                                                  frame%reduced_k, overlaps(p:q, frame%ao_first(first):last), &
                                                  response(p:q, frame%ao_first(first):last), &
                                                 atom_response(:, atom), atom_response(:, first), cell_response, reduced_k_response)
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(first)%gto_basis_set, frame%atomic_cache(ikind)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, first), frame%cell, frame%images, &
                                                  frame%reduced_k, overlaps(p:q, frame%ao_first(first):last))
            END IF
         END DO
      END DO
      CALL nc_projector_correction(frame, overlaps, response, atom_response, cell_response, reduced_k_response)
   END SUBROUTINE atomic_coefficients

! **************************************************************************************************
!> \brief Reconstruction correction to the native Gaussian kinetic matrix and the one-center overlap correction.
!>        The kinetic correction equals -W^dagger T W plus its finite-map residual.
!>        Adding the transformed original D gives the intended hard D-T representation.
!> \param frame Atomic radial data and either local or coupled inverse coefficients.
!> \param projector_metric Original metric selected by the functional, without substituting q_wave.
!> \param kinetic Owned correction to the ordinary Gaussian kinetic matrix.
!> \param metric Owned one-center overlap correction. Full GAPW assembles its charge metric separately.
!> \param kinetic_response Optional owned joint kinetic response, with metric_response and geometry.
!> \param metric_response Optional owned joint metric response.
!> \param atom_response Optional nuclear and Gaussian-center displacement.
!> \param cell_response Optional lattice displacement.
!> \param reduced_k_response Optional reduced Bloch-vector displacement.
!> \param coefficients_response Optional precomputed coefficient response for this frame and geometry variation.
!> \param kinds Native atom grids for intercenter terms with a uniform-grid defining projection.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_atomic_operators(frame, projector_metric, kinetic, metric, kinetic_response, metric_response, &
                                              atom_response, cell_response, reduced_k_response, coefficients_response, kinds)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(IN)                            :: projector_metric(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: kinetic(:, :), metric(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: kinetic_response(:, :), &
                                                            metric_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL, TARGET          :: coefficients_response(:, :)
      TYPE(qs_kind_type), INTENT(IN), OPTIONAL           :: kinds(:)

      COMPLEX(dp), ALLOCATABLE :: cross(:, :), dcross(:, :), dl(:, :), dz(:, :), laplacian(:, :), &
         mixed(:, :), overlaps(:, :), rs(:, :), rt(:, :), z(:, :), zero_ao(:, :), &
         zero_projectors(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: owned_dw(:, :)
      COMPLEX(dp), POINTER                               :: dw(:, :)
      INTEGER                                            :: atom, b, center, first, ikind, last, n, &
                                                            np, p, q
      LOGICAL                                            :: calculate_response

      CPASSERT(ALLOCATED(frame%atomic_cache))
      n = SIZE(frame%coefficients, 2)
      np = SIZE(frame%coefficients, 1)
      CPASSERT(ALL(SHAPE(projector_metric) == [np, np]))
      ALLOCATE (kinetic(n, n), metric(n, n))
      kinetic = CMPLX(0.0_dp, 0.0_dp, dp)
      metric = CMPLX(0.0_dp, 0.0_dp, dp)
      calculate_response = PRESENT(kinetic_response) .OR. PRESENT(metric_response)
      IF (calculate_response) THEN
         CPASSERT(PRESENT(kinetic_response))
         CPASSERT(PRESENT(metric_response))
         CPASSERT(PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response) .AND. PRESENT(reduced_k_response))
         ALLOCATE (kinetic_response(n, n), metric_response(n, n))
         kinetic_response = CMPLX(0.0_dp, 0.0_dp, dp)
         metric_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (frame%direct) RETURN
      IF (calculate_response) THEN
         ALLOCATE (zero_ao(n, n))
         zero_ao = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (PRESENT(coefficients_response)) THEN
            CPASSERT(ALL(SHAPE(coefficients_response) == [np, n]))
            dw => coefficients_response
         ELSE
            CPASSERT(frame%atom_local)
            ALLOCATE (owned_dw(np, n), overlaps(np, n))
            dw => owned_dw
            CALL atomic_coefficients(frame, overlaps, dw, atom_response, cell_response, reduced_k_response)
         END IF
      END IF
      DO center = 1, SIZE(frame%center_atoms)
         ikind = frame%center_kinds(center)
         IF (.NOT. frame%atom_local) THEN
            IF (frame%delta_cache(ikind)%radius <= 0.0_dp) CYCLE
         END IF
         atom = frame%center_atoms(center)
         p = frame%projector_first(center)
         q = frame%projector_last(center)
         ALLOCATE (z(q - p + 1, n), laplacian(q - p + 1, n))
         IF (calculate_response) THEN
            ALLOCATE (dz(q - p + 1, n), dl(q - p + 1, n), zero_projectors(q - p + 1, q - p + 1))
            zero_projectors = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
         DO b = 1, SIZE(frame%bases)
            first = frame%ao_first(b)
            last = frame%ao_last(b)
            IF (calculate_response) THEN
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(ikind)%difference, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, frame%images, &
                                                  frame%reduced_k, z(:, first:last), dz(:, first:last), &
                                                  atom_response(:, atom), atom_response(:, b), cell_response, reduced_k_response, &
                                                  laplacian(:, first:last), dl(:, first:last))
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(ikind)%difference, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, frame%images, &
                                                  frame%reduced_k, z(:, first:last), kinetic=laplacian(:, first:last))
            END IF
         END DO
         ASSOCIATE (atomic => frame%atomic_cache(ikind), w => frame%coefficients(p:q, :))
            CALL upf_inverse_atomic_residual(atomic, w, z, laplacian, rt, rs)
            kinetic(:, :) = kinetic + rt - MATMUL(CONJG(TRANSPOSE(w)), MATMUL(atomic%kinetic, w))
            metric(:, :) = metric + rs + MATMUL(CONJG(TRANSPOSE(w)), &
                                                MATMUL(projector_metric(p:q, p:q) - atomic%wave_overlap, w))
            IF (calculate_response) THEN
               CALL upf_inverse_operator_response(zero_ao, CONJG(TRANSPOSE(laplacian)), laplacian, &
                                                  CMPLX(atomic%difference_kinetic, 0.0_dp, dp), zero_projectors, w, &
                                                  CONJG(TRANSPOSE(dl)), dl, zero_projectors, zero_projectors, dw(p:q, :), rt)
               CALL upf_inverse_operator_response(zero_ao, CONJG(TRANSPOSE(z)), z, &
                                                  CMPLX(atomic%difference_overlap, 0.0_dp, dp), projector_metric(p:q, p:q), w, &
                                                  CONJG(TRANSPOSE(dz)), dz, zero_projectors, zero_projectors, dw(p:q, :), rs)
               kinetic_response(:, :) = kinetic_response + rt
               metric_response(:, :) = metric_response + rs
            END IF
         END ASSOCIATE
         DEALLOCATE (z, laplacian, rt, rs)
         IF (calculate_response) DEALLOCATE (dz, dl, zero_projectors)
      END DO
      IF (frame%atom_local) RETURN
      ALLOCATE (cross(np, np))
      IF (calculate_response) THEN
         ALLOCATE (dcross(np, np), mixed(n, n))
         CALL qs_upf_inverse_cross_kinetic(frame, cross, dcross, atom_response, cell_response, reduced_k_response, kinds)
         mixed(:, :) = MATMUL(CONJG(TRANSPOSE(dw)), MATMUL(cross, frame%coefficients))
         kinetic_response(:, :) = kinetic_response + mixed + CONJG(TRANSPOSE(mixed)) + &
                                  MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(dcross, frame%coefficients))
      ELSE
         CALL qs_upf_inverse_cross_kinetic(frame, cross, kinds=kinds)
      END IF
      kinetic(:, :) = kinetic + MATMUL(CONJG(TRANSPOSE(frame%coefficients)), MATMUL(cross, frame%coefficients))
   END SUBROUTINE qs_upf_inverse_atomic_operators

! **************************************************************************************************
!> \brief Split Gaussian contractions once per kind for the signed reconstruction quadrature.
!> \param ks_env Quickstep environment identifying mixed GTH systems.
!> \param frame Inverse frame with the radial support of each partial-wave difference.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_split_basis(ks_env, frame)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_type), INTENT(INOUT)           :: frame

      INTEGER                                            :: atom, center, cfirst, clast, ipgf, iset, &
                                                            kind, ncart, rfirst, rlast
      REAL(dp)                                           :: radius
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      LOGICAL :: visited(SIZE(frame%delta_cache))

      ! Local GTH terms subtract a Gaussian-only matrix on the native grid.
      ! Use the same Gaussian quadrature for this subtraction and its response.
      CALL get_ks_env(ks_env, qs_kind_set=kinds)
      DO kind = 1, SIZE(kinds)
         IF (.NOT. kinds(kind)%ghost .AND. ASSOCIATED(kinds(kind)%gth_potential)) RETURN
      END DO
      ALLOCATE (frame%contractions(SIZE(frame%delta_cache)), frame%compact_center(SIZE(frame%bases)))
      frame%compact_center = 0
      visited = .FALSE.
      DO center = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(center)
         kind = frame%center_kinds(center)
         radius = frame%delta_cache(kind)%radius
         basis => frame%bases(atom)%gto_basis_set
         IF (radius <= 0.0_dp .OR. .NOT. ASSOCIATED(basis%pgf_radius)) CYCLE
         ASSOCIATE (split => frame%contractions(kind))
            IF (.NOT. visited(kind)) THEN
               visited(kind) = .TRUE.
               ! Keep the split fixed across cutoffs and strains. Only move primitives
               ! whose screened support is entirely inside the reconstruction region.
               DO iset = 1, basis%nset
                  ncart = ncoset(basis%lmax(iset))
                  cfirst = basis%first_sgf(1, iset)
                  clast = basis%last_sgf(basis%nshell(iset), iset)
                  DO ipgf = 1, basis%npgf(iset)
                     IF (basis%pgf_radius(ipgf, iset) <= 0.0_dp .OR. basis%pgf_radius(ipgf, iset) >= radius) CYCLE
                     IF (.NOT. ALLOCATED(split%smooth)) ALLOCATE (split%smooth, SOURCE=basis%sphi)
                     rlast = ipgf*ncart
                     rfirst = rlast - ncart + 1
                     split%smooth(rfirst:rlast, cfirst:clast) = 0.0_dp
                  END DO
               END DO
               IF (ALLOCATED(split%smooth)) ALLOCATE (split%half, SOURCE=0.5_dp*(split%smooth + basis%sphi))
            END IF
            IF (ALLOCATED(split%smooth)) frame%compact_center(atom) = center
         END ASSOCIATE
      END DO
   END SUBROUTINE qs_upf_inverse_split_basis

! **************************************************************************************************
!> \brief Evaluate another point batch with the existing inverse transformation.
!>        Point values and gradients use the original frame's W and fixed image set.
!>        A geometry response requires dW from that frame's defining quadrature, rather than
!>        a new inverse fitted to the evaluation points or their integration weights.
!> \param frame Prepared inverse frame, including borrowed live native bases.
!> \param points New local Cartesian points, indexed (axis,point), possibly empty.
!> \param soft Inverse-transformed basis values, overwritten.
!> \param gradient Optional physical spatial gradients, overwritten.
!> \param soft_response Optional joint response, required with the other response arguments.
!> \param gradient_response Optional physical-gradient response.
!> \param point_response Optional Cartesian motion of the evaluation points.
!> \param atom_response Optional Cartesian motion of all native atoms.
!> \param cell_response Optional lattice response at fixed reduced Bloch convention.
!> \param reduced_k_response Optional reduced Bloch-vector response.
!> \param coefficients_response Optional dW from the original frame's quadrature response.
!> \param gaussian Optional untransformed Gaussian values at the same points.
!> \param gaussian_gradient Optional physical Gaussian gradients at the same points.
!> \param gaussian_response Optional Gaussian response from the same joint geometry evaluation.
!> \param gaussian_gradient_response Optional Gaussian-gradient response, requiring gradient_response.
!> \param laplacian Optional spatial Laplacian of the inverse-transformed basis.
!> \param laplacian_response Optional joint geometry and Bloch response of that Laplacian.
!> \param row_center Signed reconstruction center for each quadrature row, zero on the native grid.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_evaluate(frame, points, soft, gradient, soft_response, gradient_response, &
                                      point_response, atom_response, cell_response, reduced_k_response, &
                                      coefficients_response, gaussian, gaussian_gradient, &
                                      gaussian_response, gaussian_gradient_response, laplacian, laplacian_response, row_center)
      TYPE(qs_upf_inverse_type), INTENT(IN), TARGET      :: frame
      REAL(dp), INTENT(IN)                               :: points(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: soft(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: gradient(:, :, :), soft_response(:, :), &
                                                            gradient_response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL :: gaussian(:, :), gaussian_gradient(:, :, :), &
         gaussian_response(:, :), gaussian_gradient_response(:, :, :), laplacian(:, :), &
         laplacian_response(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: row_center(:)

      COMPLEX(dp), ALLOCATABLE                           :: chi(:, :), dchi(:, :), ddelta(:, :), &
                                                            delta(:, :), dgc(:, :, :), dgd(:, :, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: dlc(:, :), dld(:, :), gc(:, :, :), &
                                                            gd(:, :, :), lc(:, :), ld(:, :)
      COMPLEX(dp), POINTER                               :: field_gradient(:, :, :), &
                                                            field_laplacian(:, :), &
                                                            field_laplacian_response(:, :)
      INTEGER                                            :: atom, axis, center, first, hi, i, ikind, &
                                                            last, lo, nao, npoint, nproj
      LOGICAL                                            :: calculate_gradient, calculate_response, &
                                                            gaussian_only
      REAL(dp)                                           :: factor
      TYPE(gto_basis_set_type)                           :: basis

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(SIZE(points, 1) == 3)
      npoint = SIZE(points, 2)
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      CPASSERT(ALL(SHAPE(soft) == [npoint, nao]))
      IF (PRESENT(gradient)) THEN
         CPASSERT(ALL(SHAPE(gradient) == [npoint, nao, 3]))
      END IF
      calculate_gradient = PRESENT(gradient) .OR. PRESENT(gaussian_gradient) .OR. PRESENT(gradient_response)
      calculate_response = PRESENT(soft_response) .OR. PRESENT(gradient_response) .OR. &
                           PRESENT(point_response) .OR. PRESENT(atom_response) .OR. &
                           PRESENT(cell_response) .OR. PRESENT(reduced_k_response) .OR. &
                           PRESENT(coefficients_response) .OR. PRESENT(gaussian_response) .OR. &
                           PRESENT(gaussian_gradient_response) .OR. PRESENT(laplacian_response)
      IF (PRESENT(laplacian)) THEN
         CPASSERT(ALL(SHAPE(laplacian) == SHAPE(soft)))
      END IF
      IF (PRESENT(laplacian_response)) THEN
         CPASSERT(ALL(SHAPE(laplacian_response) == SHAPE(soft)))
      END IF
      IF (calculate_response) THEN
         CPASSERT(PRESENT(soft_response))
         CPASSERT(PRESENT(point_response) .AND. PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response) .AND. PRESENT(reduced_k_response))
         CPASSERT(PRESENT(coefficients_response))
         CPASSERT(ALL(SHAPE(soft_response) == [npoint, nao]))
         IF (PRESENT(gradient_response)) THEN
            CPASSERT(ALL(SHAPE(gradient_response) == [npoint, nao, 3]))
         END IF
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         CPASSERT(ALL(SHAPE(coefficients_response) == SHAPE(frame%coefficients)))
      END IF
      ALLOCATE (chi(npoint, nao))
      IF (calculate_gradient) ALLOCATE (gc(npoint, nao, 3))
      IF (PRESENT(laplacian) .OR. PRESENT(laplacian_response)) ALLOCATE (lc(npoint, nao))
      IF (PRESENT(laplacian_response)) ALLOCATE (dlc(npoint, nao))
      IF (calculate_response) THEN
         ALLOCATE (dchi(npoint, nao))
         IF (PRESENT(gradient_response)) ALLOCATE (dgc(npoint, nao, 3))
      END IF
      NULLIFY (field_gradient, field_laplacian, field_laplacian_response)
      DO atom = 1, SIZE(frame%bases)
         first = frame%ao_first(atom)
         last = frame%ao_last(atom)
         basis = frame%bases(atom)%gto_basis_set
         center = 0
         IF (PRESENT(row_center) .AND. ALLOCATED(frame%compact_center)) center = frame%compact_center(atom)
         lo = 1
         DO WHILE (lo <= npoint)
            hi = npoint
            IF (center > 0) THEN
               hi = lo
               DO WHILE (hi < npoint)
                  IF (row_center(hi + 1) /= row_center(lo)) EXIT
                  hi = hi + 1
               END DO
               ! As for the partial-wave differences, count each interatomic
               ! product half on each center, even when their supports overlap.
               ikind = frame%center_kinds(center)
               IF (row_center(lo) == center) THEN
                  basis%sphi => frame%bases(atom)%gto_basis_set%sphi
               ELSE IF (row_center(lo) == 0 .OR. row_center(lo) == -center) THEN
                  basis%sphi => frame%contractions(ikind)%smooth
               ELSE
                  basis%sphi => frame%contractions(ikind)%half
               END IF
            END IF
            IF (calculate_gradient) field_gradient => gc(lo:hi, first:last, :)
            IF (ALLOCATED(lc)) field_laplacian => lc(lo:hi, first:last)
            IF (ALLOCATED(dlc)) field_laplacian_response => dlc(lo:hi, first:last)
            IF (PRESENT(gradient_response)) THEN
               CALL gaussian_basis_fields_periodic(basis, points(:, lo:hi), frame%positions(:, atom), &
                                                   frame%cell, frame%images, frame%reduced_k, chi(lo:hi, first:last), &
                                                   field_gradient, dchi(lo:hi, first:last), dgc(lo:hi, first:last, :), &
                                                   point_response(:, lo:hi), atom_response(:, atom), cell_response, &
                                                   reduced_k_response, &
                                                   laplacian=field_laplacian, laplacian_response=field_laplacian_response)
            ELSE IF (calculate_response) THEN
               CALL gaussian_basis_fields_periodic(basis, points(:, lo:hi), frame%positions(:, atom), &
                                                   frame%cell, frame%images, frame%reduced_k, chi(lo:hi, first:last), &
                                                   field_gradient, response=dchi(lo:hi, first:last), &
                                                   point_response=point_response(:, lo:hi), &
                                                   center_response=atom_response(:, atom), &
                                                   cell_response=cell_response, reduced_k_response=reduced_k_response, &
                                                   laplacian=field_laplacian, laplacian_response=field_laplacian_response)
            ELSE
               CALL gaussian_basis_fields_periodic(basis, points(:, lo:hi), frame%positions(:, atom), &
                                                   frame%cell, frame%images, frame%reduced_k, chi(lo:hi, first:last), &
                                                   field_gradient, laplacian=field_laplacian)
            END IF
            lo = hi + 1
         END DO
      END DO
      IF (PRESENT(gaussian)) THEN
         CPASSERT(ALL(SHAPE(gaussian) == [npoint, nao]))
         gaussian = chi
      END IF
      IF (PRESENT(gaussian_gradient)) THEN
         CPASSERT(ALL(SHAPE(gaussian_gradient) == [npoint, nao, 3]))
         gaussian_gradient = gc
      END IF
      IF (PRESENT(gaussian_response)) THEN
         CPASSERT(ALL(SHAPE(gaussian_response) == [npoint, nao]))
         gaussian_response = dchi
      END IF
      IF (PRESENT(gaussian_gradient_response)) THEN
         CPASSERT(PRESENT(gradient_response))
         CPASSERT(ALL(SHAPE(gaussian_gradient_response) == [npoint, nao, 3]))
         gaussian_gradient_response = dgc
      END IF
      gaussian_only = frame%direct
      IF (PRESENT(row_center)) gaussian_only = gaussian_only .OR. ALL(row_center == 0)
      IF (gaussian_only) THEN
         ! Direct orbitals and the native-grid part of the signed quadrature are pure Gaussians.
         ! The projectors still enter the operator and charge through their separate contractions.
         soft = chi
         IF (PRESENT(gradient)) gradient = gc
         IF (PRESENT(soft_response)) soft_response = dchi
         IF (PRESENT(gradient_response)) gradient_response = dgc
         IF (PRESENT(laplacian)) laplacian = lc
         IF (PRESENT(laplacian_response)) laplacian_response = dlc
         RETURN
      END IF
      ALLOCATE (delta(npoint, nproj))
      IF (calculate_gradient) ALLOCATE (gd(npoint, nproj, 3))
      IF (ALLOCATED(lc)) ALLOCATE (ld(npoint, nproj))
      IF (ALLOCATED(dlc)) ALLOCATE (dld(npoint, nproj))
      IF (calculate_response) THEN
         ALLOCATE (ddelta(npoint, nproj))
         IF (PRESENT(gradient_response)) ALLOCATE (dgd(npoint, nproj, 3))
      END IF
      NULLIFY (field_gradient, field_laplacian, field_laplacian_response)
      DO center = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         IF (calculate_gradient) field_gradient => gd(:, first:last, :)
         IF (ALLOCATED(ld)) field_laplacian => ld(:, first:last)
         IF (ALLOCATED(dld)) field_laplacian_response => dld(:, first:last)
         IF (PRESENT(gradient_response)) THEN
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, delta(:, first:last), field_gradient, &
                                            ddelta(:, first:last), dgd(:, first:last, :), point_response, atom_response(:, atom), &
                                            cell_response, reduced_k_response, &
                                            laplacian=field_laplacian, laplacian_response=field_laplacian_response)
         ELSE IF (calculate_response) THEN
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, delta(:, first:last), field_gradient, &
                                            response=ddelta(:, first:last), points_response=point_response, &
                                            center_response=atom_response(:, atom), cell_response=cell_response, &
                                            reduced_k_response=reduced_k_response, &
                                            laplacian=field_laplacian, laplacian_response=field_laplacian_response)
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, delta(:, first:last), field_gradient, &
                                            laplacian=field_laplacian)
         END IF
         IF (PRESENT(row_center)) THEN
            ! A positive row includes the center and half of every other center.
            ! Its negative partner contains only the halves from the other centers.
            DO i = 1, npoint
               IF (row_center(i) == center) CYCLE
               factor = 0.5_dp
               IF (row_center(i) == 0 .OR. row_center(i) == -center) factor = 0.0_dp
               delta(i, first:last) = factor*delta(i, first:last)
               IF (ALLOCATED(gd)) gd(i, first:last, :) = factor*gd(i, first:last, :)
               IF (ALLOCATED(ddelta)) ddelta(i, first:last) = factor*ddelta(i, first:last)
               IF (ALLOCATED(dgd)) dgd(i, first:last, :) = factor*dgd(i, first:last, :)
               IF (ALLOCATED(ld)) ld(i, first:last) = factor*ld(i, first:last)
               IF (ALLOCATED(dld)) dld(i, first:last) = factor*dld(i, first:last)
            END DO
         END IF
      END DO
      CALL upf_inverse_basis(chi, delta, frame%coefficients, soft)
      IF (calculate_response) THEN
         CALL upf_inverse_basis_response(dchi, delta, ddelta, frame%coefficients, coefficients_response, soft_response)
      END IF
      IF (PRESENT(laplacian)) CALL upf_inverse_basis(lc, ld, frame%coefficients, laplacian)
      IF (PRESENT(laplacian_response)) THEN
         CALL upf_inverse_basis_response(dlc, ld, dld, frame%coefficients, coefficients_response, laplacian_response)
      END IF
      DO axis = 1, 3
         IF (PRESENT(gradient)) THEN
            CALL upf_inverse_basis(gc(:, :, axis), gd(:, :, axis), frame%coefficients, gradient(:, :, axis))
         END IF
         IF (PRESENT(gradient_response)) THEN
            CALL upf_inverse_basis_response(dgc(:, :, axis), gd(:, :, axis), dgd(:, :, axis), frame%coefficients, &
                                            coefficients_response, gradient_response(:, :, axis))
         END IF
      END DO
   END SUBROUTINE qs_upf_inverse_evaluate

! **************************************************************************************************
!> \brief Complete complex transition integrals between two prepared inverse Bloch frames.
!>        The original inverse coefficients are reused on the auxiliary quadrature. Q integrals
!>        are supplied separately, retaining the original augmentation and its image phases.
!> \param left_frame Original left inverse frame.
!> \param right_frame Independent right frame, possibly at a different Bloch vector.
!> \param points Common local auxiliary integration points.
!> \param weights Original local integration measure.
!> \param potential Complex local auxiliary potentials, with the auxiliary conjugation/phase.
!> \param augmentation Complete replicated original Q integrals in the two projector coordinates.
!> \param integrals New complete rectangular transition block.
!> \param comm Optional communicator partitioning the auxiliary point rows.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_transition(left_frame, right_frame, points, weights, potential, &
                                        augmentation, integrals, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      COMPLEX(dp), INTENT(IN)                            :: potential(:, :), augmentation(:, :, :)
      COMPLEX(dp), INTENT(OUT)                           :: integrals(:, :, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      COMPLEX(dp), ALLOCATABLE                           :: left(:, :), lg(:, :, :), rg(:, :, :), &
                                                            right(:, :)
      INTEGER                                            :: nl, npoint, nr

      npoint = SIZE(points, 2)
      nl = SIZE(left_frame%coefficients, 2)
      nr = SIZE(right_frame%coefficients, 2)
      ALLOCATE (left(npoint, nl), right(npoint, nr), lg(npoint, nl, 3), rg(npoint, nr, 3))
      CALL qs_upf_inverse_evaluate(left_frame, points, left, lg)
      CALL qs_upf_inverse_evaluate(right_frame, points, right, rg)
      CALL upf_inverse_exchange_block(left, right, weights, potential, left_frame%coefficients, &
                                      right_frame%coefficients, augmentation, integrals, comm)
   END SUBROUTINE qs_upf_inverse_transition

! **************************************************************************************************
!> \brief Joint geometry/Bloch response of complete inverse transition integrals.
!>        dW must come from each original frame's defining quadrature response, including the
!>        coupled inverse solve. Re-solving on the auxiliary quadrature changes the inverse map.
!> \param left_frame ...
!> \param right_frame ...
!> \param points ...
!> \param weights ...
!> \param potential ...
!> \param augmentation ...
!> \param point_response Motion of the common auxiliary quadrature points.
!> \param weights_response Response of the auxiliary integration measure.
!> \param potential_response Response of the complex auxiliary potential and its image phases.
!> \param augmentation_response Complete replicated original Q integral response.
!> \param atom_response Common nuclear and Gaussian-center motion in native atom order.
!> \param cell_response Common lattice response.
!> \param left_k_response Left reduced Bloch-vector response.
!> \param right_k_response Right reduced Bloch-vector response.
!> \param left_coefficients_response dW from the original left frame.
!> \param right_coefficients_response dW from the original right frame.
!> \param response New complete transition response block.
!> \param comm ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_transition_response(left_frame, right_frame, points, weights, potential, &
                                                 augmentation, point_response, weights_response, potential_response, &
                                                 augmentation_response, atom_response, cell_response, left_k_response, &
                                                 right_k_response, left_coefficients_response, &
                                                 right_coefficients_response, response, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      COMPLEX(dp), INTENT(IN)                            :: potential(:, :), augmentation(:, :, :)
      REAL(dp), INTENT(IN)                               :: point_response(:, :), weights_response(:)
      COMPLEX(dp), INTENT(IN)                            :: potential_response(:, :), &
                                                            augmentation_response(:, :, :)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            left_k_response(3), right_k_response(3)
      COMPLEX(dp), INTENT(IN) :: left_coefficients_response(:, :), &
         right_coefficients_response(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: response(:, :, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      COMPLEX(dp), ALLOCATABLE                           :: dl(:, :), dr(:, :), left(:, :), &
                                                            lg(:, :, :), rg(:, :, :), right(:, :)
      INTEGER                                            :: nl, npoint, nr

      npoint = SIZE(points, 2)
      nl = SIZE(left_frame%coefficients, 2)
      nr = SIZE(right_frame%coefficients, 2)
      ALLOCATE (left(npoint, nl), right(npoint, nr), lg(npoint, nl, 3), rg(npoint, nr, 3), dl(npoint, nl), dr(npoint, nr))
      CALL qs_upf_inverse_evaluate(left_frame, points, left, lg, soft_response=dl, point_response=point_response, &
                                   atom_response=atom_response, cell_response=cell_response, &
                                   reduced_k_response=left_k_response, coefficients_response=left_coefficients_response)
      CALL qs_upf_inverse_evaluate(right_frame, points, right, rg, soft_response=dr, point_response=point_response, &
                                   atom_response=atom_response, cell_response=cell_response, &
                                   reduced_k_response=right_k_response, coefficients_response=right_coefficients_response)
      CALL upf_inverse_exchange_response(left, right, weights, potential, left_frame%coefficients, &
                                         right_frame%coefficients, augmentation, dl, dr, weights_response, potential_response, &
                                         left_coefficients_response, right_coefficients_response, augmentation_response, &
                                         response, comm)
   END SUBROUTINE qs_upf_inverse_transition_response

! **************************************************************************************************
!> \brief Ordered physical-spin exchange pair from complete native inverse-frame transitions.
!>        Original W is retained on the auxiliary quadrature. The RI owner supplies its complete
!>        effective interaction, including any local auxiliary selection and metric weighting.
!>        Point rows are distributed; the reduced transition, densities, energy and operators
!>        are replicated. The owner counts each ordered spin/k pair once.
!> \param left_frame ...
!> \param right_frame ...
!> \param points ...
!> \param weights ...
!> \param potential ...
!> \param augmentation ...
!> \param interaction Complete Hermitian effective RI kernel in the auxiliary order.
!> \param left_density Physical occupation matrix for one spin, without its k weight.
!> \param right_density Independent right physical occupation matrix of the same spin.
!> \param prefactor Minus one-half times exchange fraction and both Bloch weights.
!> \param energy New ordered-pair energy contribution.
!> \param left_operator New left occupation derivative, including the prefactor.
!> \param right_operator New right occupation derivative, including the prefactor.
!> \param transition_adjoint Optional new complete transition energy adjoint.
!> \param interaction_adjoint Optional new effective-kernel energy adjoint.
!> \param comm Auxiliary point communicator. Replicated energy derivatives are not reduced again.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_exchange_pair(left_frame, right_frame, points, weights, potential, &
                                           augmentation, interaction, left_density, right_density, prefactor, &
                                           energy, left_operator, right_operator, transition_adjoint, &
                                           interaction_adjoint, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      COMPLEX(dp), INTENT(IN)                            :: potential(:, :), augmentation(:, :, :), &
                                                            interaction(:, :), left_density(:, :), &
                                                            right_density(:, :)
      REAL(dp), INTENT(IN)                               :: prefactor
      REAL(dp), INTENT(OUT)                              :: energy
      COMPLEX(dp), INTENT(OUT)                           :: left_operator(:, :), right_operator(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: transition_adjoint(:, :, :), &
                                                            interaction_adjoint(:, :)
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      COMPLEX(dp), ALLOCATABLE                           :: transitions(:, :, :)

      ALLOCATE (transitions(SIZE(left_frame%coefficients, 2), SIZE(right_frame%coefficients, 2), SIZE(potential, 2)))
      CALL qs_upf_inverse_transition(left_frame, right_frame, points, weights, potential, &
                                     augmentation, transitions, comm)
      CALL upf_inverse_exchange_contract(transitions, interaction, left_density, right_density, prefactor, &
                                         energy, left_operator, right_operator, transition_adjoint, interaction_adjoint)
   END SUBROUTINE qs_upf_inverse_exchange_pair

! **************************************************************************************************
!> \brief Complete ordered-pair energy response from original-frame and native RI responses.
!>        Includes both occupation matrices, the effective fitting/exchange interaction, and
!>        the full transition response. In particular no auxiliary-grid solve replaces dW.
!> \param left_frame ...
!> \param right_frame ...
!> \param points ...
!> \param weights ...
!> \param potential ...
!> \param augmentation ...
!> \param interaction ...
!> \param left_density ...
!> \param right_density ...
!> \param prefactor Geometry-independent ordered spin/k prefactor.
!> \param point_response ...
!> \param weights_response ...
!> \param potential_response ...
!> \param augmentation_response ...
!> \param interaction_response Full RI owner's effective-kernel response.
!> \param left_density_response Full left occupation response in the native AO coordinates.
!> \param right_density_response Full right occupation response.
!> \param atom_response ...
!> \param cell_response ...
!> \param left_k_response ...
!> \param right_k_response ...
!> \param left_coefficients_response ...
!> \param right_coefficients_response ...
!> \param energy New unperturbed ordered-pair energy.
!> \param response New joint directional energy response, counted once by its owner.
!> \param comm ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_exchange_pair_response(left_frame, right_frame, points, weights, potential, &
                                                    augmentation, interaction, left_density, right_density, prefactor, &
                                                    point_response, weights_response, potential_response, &
                                                    augmentation_response, interaction_response, left_density_response, &
                                                    right_density_response, atom_response, cell_response, &
                                                    left_k_response, right_k_response, left_coefficients_response, &
                                                    right_coefficients_response, energy, response, comm)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      REAL(dp), INTENT(IN)                               :: points(:, :), weights(:)
      COMPLEX(dp), INTENT(IN)                            :: potential(:, :), augmentation(:, :, :), &
                                                            interaction(:, :), left_density(:, :), &
                                                            right_density(:, :)
      REAL(dp), INTENT(IN)                               :: prefactor, point_response(:, :), &
                                                            weights_response(:)
      COMPLEX(dp), INTENT(IN) :: potential_response(:, :), augmentation_response(:, :, :), &
         interaction_response(:, :), left_density_response(:, :), right_density_response(:, :)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            left_k_response(3), right_k_response(3)
      COMPLEX(dp), INTENT(IN) :: left_coefficients_response(:, :), &
         right_coefficients_response(:, :)
      REAL(dp), INTENT(OUT)                              :: energy, response
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: comm

      COMPLEX(dp), ALLOCATABLE                           :: di(:, :, :), gi(:, :, :), gr(:, :), &
                                                            hl(:, :), hr(:, :)
      INTEGER                                            :: naux, nl, nr

      nl = SIZE(left_frame%coefficients, 2)
      nr = SIZE(right_frame%coefficients, 2)
      naux = SIZE(potential, 2)
      CPASSERT(ALL(SHAPE(left_density_response) == [nl, nl]))
      CPASSERT(ALL(SHAPE(right_density_response) == [nr, nr]))
      CPASSERT(ALL(SHAPE(interaction_response) == [naux, naux]))
      ALLOCATE (di(nl, nr, naux), gi(nl, nr, naux), gr(naux, naux), hl(nl, nl), hr(nr, nr))
      CALL qs_upf_inverse_exchange_pair(left_frame, right_frame, points, weights, potential, augmentation, &
                                        interaction, left_density, right_density, prefactor, energy, hl, hr, gi, gr, comm)
      CALL qs_upf_inverse_transition_response(left_frame, right_frame, points, weights, potential, augmentation, &
                                              point_response, weights_response, potential_response, augmentation_response, &
                                              atom_response, cell_response, left_k_response, right_k_response, &
                                              left_coefficients_response, right_coefficients_response, di, comm)
      response = REAL(SUM(CONJG(gi)*di) + SUM(CONJG(gr)*interaction_response) + &
                      SUM(CONJG(hl)*left_density_response) + SUM(CONJG(hr)*right_density_response), dp)
   END SUBROUTINE qs_upf_inverse_exchange_pair_response

! **************************************************************************************************
!> \brief Center contribution d_a=-Delta_a*W_a to the inverse-minus-Gaussian field.
!>        W_a uses the prepared local inverse or the full coupled reference solve.
!>        Pair this difference with the complete soft-plus-Gaussian field for center residuals.
!>        No spatial partition is applied, including when original wave supports overlap.
!> \param frame Existing inverse and original radial cache.
!> \param center Index in the original frame's center/projector order.
!> \param points Local Cartesian points, possibly an empty batch.
!> \param difference Center difference in the full AO order.
!> \param gradient Optional physical Cartesian gradient of that center difference.
!> \param difference_response Optional joint field response, with all other response arguments.
!> \param gradient_response Optional physical-gradient response.
!> \param point_response Optional Cartesian evaluation-point motion.
!> \param atom_response Optional Cartesian motion of all native atoms.
!> \param cell_response Optional lattice motion.
!> \param reduced_k_response Optional reduced Bloch-vector motion.
!> \param coefficients_response Optional dW from the original defining quadrature.
!> \param image_shift Optional single lattice image. Use zero for an unpartitioned home-center density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_center_fields(frame, center, points, difference, gradient, &
                                           difference_response, gradient_response, point_response, &
                                           atom_response, cell_response, reduced_k_response, coefficients_response, image_shift)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center
      REAL(dp), INTENT(IN)                               :: points(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: difference(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: gradient(:, :, :), &
                                                            difference_response(:, :), &
                                                            gradient_response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: image_shift(3)

      COMPLEX(dp), ALLOCATABLE                           :: ddelta(:, :), delta(:, :), dgd(:, :, :), &
                                                            gd(:, :, :)
      INTEGER                                            :: atom, axis, first, ikind, last, nao, np, &
                                                            nproj
      INTEGER, ALLOCATABLE                               :: images(:, :)
      LOGICAL                                            :: calculate_response

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(center >= 1 .AND. center <= SIZE(frame%center_atoms))
      CPASSERT(SIZE(points, 1) == 3)
      IF (PRESENT(image_shift)) THEN
         CPASSERT(ALL(image_shift*frame%periodicity == image_shift))
         ALLOCATE (images(3, 1))
         images(:, 1) = image_shift
      ELSE
         ALLOCATE (images(3, SIZE(frame%images, 2)))
         images(:, :) = frame%images
      END IF
      atom = frame%center_atoms(center)
      ikind = frame%center_kinds(center)
      first = frame%projector_first(center)
      last = frame%projector_last(center)
      np = SIZE(points, 2)
      nao = SIZE(frame%coefficients, 2)
      nproj = last - first + 1
      CPASSERT(ALL(SHAPE(difference) == [np, nao]))
      IF (PRESENT(gradient)) THEN
         CPASSERT(ALL(SHAPE(gradient) == [np, nao, 3]))
      END IF
      calculate_response = PRESENT(difference_response) .OR. PRESENT(gradient_response) .OR. &
                           PRESENT(point_response) .OR. PRESENT(atom_response) .OR. &
                           PRESENT(cell_response) .OR. PRESENT(reduced_k_response) .OR. &
                           PRESENT(coefficients_response)
      ALLOCATE (delta(np, nproj))
      IF (PRESENT(gradient) .OR. PRESENT(gradient_response)) ALLOCATE (gd(np, nproj, 3))
      IF (calculate_response) THEN
         CPASSERT(PRESENT(difference_response))
         CPASSERT(PRESENT(point_response) .AND. PRESENT(atom_response))
         CPASSERT(PRESENT(cell_response) .AND. PRESENT(reduced_k_response))
         CPASSERT(PRESENT(coefficients_response))
         CPASSERT(ALL(SHAPE(difference_response) == [np, nao]))
         IF (PRESENT(gradient_response)) THEN
            CPASSERT(ALL(SHAPE(gradient_response) == [np, nao, 3]))
         END IF
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         CPASSERT(ALL(SHAPE(coefficients_response) == SHAPE(frame%coefficients)))
         ALLOCATE (ddelta(np, nproj))
         IF (PRESENT(gradient_response)) THEN
            ALLOCATE (dgd(np, nproj, 3))
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                            frame%cell, images, frame%reduced_k, delta, gd, ddelta, dgd, &
                                            point_response, atom_response(:, atom), cell_response, reduced_k_response)
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                            frame%cell, images, frame%reduced_k, delta, gd, response=ddelta, &
                                            points_response=point_response, center_response=atom_response(:, atom), &
                                            cell_response=cell_response, reduced_k_response=reduced_k_response)
         END IF
         difference_response = -MATMUL(ddelta, frame%coefficients(first:last, :)) - &
                               MATMUL(delta, coefficients_response(first:last, :))
      ELSE
         CALL upf_radial_fields_periodic(frame%delta_cache(ikind), points, frame%positions(:, atom), &
                                         frame%cell, images, frame%reduced_k, delta, gd)
      END IF
      difference = -MATMUL(delta, frame%coefficients(first:last, :))
      DO axis = 1, 3
         IF (PRESENT(gradient)) gradient(:, :, axis) = -MATMUL(gd(:, :, axis), frame%coefficients(first:last, :))
         IF (PRESENT(gradient_response)) THEN
            gradient_response(:, :, axis) = -MATMUL(dgd(:, :, axis), frame%coefficients(first:last, :)) - &
                                            MATMUL(gd(:, :, axis), coefficients_response(first:last, :))
         END IF
      END DO
   END SUBROUTINE qs_upf_inverse_center_fields

! **************************************************************************************************
!> \brief Joint point/atom/cell/Bloch response in the same native AO and projector frame.
!> \param frame Prepared fields whose native bases remain alive and unchanged.
!> \param point_response Cartesian local point response.
!> \param atom_response Cartesian response of every native atom, including ghost/NC basis centers.
!> \param cell_response Lattice response at the same reduced Bloch convention.
!> \param reduced_k_response Reduced Bloch-vector response.
!> \param weights_response Response of the original local measure.
!> \param coefficients_response Response of W=K^-1 B.
!> \param soft_response Optional response of the inverse AO values.
!> \param gradient_response Optional response of their physical spatial gradients.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_response(frame, point_response, atom_response, cell_response, reduced_k_response, &
                                      weights_response, coefficients_response, soft_response, gradient_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN) :: point_response(:, :), atom_response(:, :), cell_response(3, 3), &
         reduced_k_response(3), weights_response(:)
      COMPLEX(dp), INTENT(OUT)                           :: coefficients_response(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: soft_response(:, :), &
                                                            gradient_response(:, :, :)

      COMPLEX(dp), ALLOCATABLE :: db(:, :), dbeta(:, :), dchi(:, :), ddelta(:, :), dg(:, :, :), &
         dgc(:, :, :), dgd(:, :, :), dk(:, :), ds(:, :), gradient(:, :, :), soft(:, :)
      INTEGER                                            :: axis, block, hi, lo, m, nao, npoint, &
                                                            nproj

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(ALL(SHAPE(point_response) == SHAPE(frame%points)))
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
      CPASSERT(SIZE(weights_response) == SIZE(frame%weights))
      npoint = SIZE(frame%weights)
      nao = SIZE(frame%gaussian, 2)
      nproj = SIZE(frame%coefficients, 1)
      CPASSERT(ALL(SHAPE(coefficients_response) == [nproj, nao]))
      IF (PRESENT(soft_response)) THEN
         CPASSERT(ALL(SHAPE(soft_response) == [npoint, nao]))
      END IF
      IF (PRESENT(gradient_response)) THEN
         CPASSERT(ALL(SHAPE(gradient_response) == [npoint, nao, 3]))
      END IF
      IF (.NOT. frame%fields_stored .OR. ALLOCATED(frame%defining_atom_grids) .OR. &
          (frame%atom_local .AND. .NOT. PRESENT(soft_response) .AND. .NOT. PRESENT(gradient_response))) THEN
         ALLOCATE (db(nproj, nao))
         IF (frame%atom_local) THEN
            CALL atomic_coefficients(frame, db, coefficients_response, atom_response, cell_response, reduced_k_response)
         ELSE
            ALLOCATE (dk(nproj, nproj))
            CALL defining_pairs(frame, coupling_response=dk, overlaps_response=db, point_response=point_response, &
                                atom_response=atom_response, cell_response=cell_response, &
                                reduced_k_response=reduced_k_response, weights_response=weights_response)
            CALL upf_inverse_project_response(frame%inverse, frame%coefficients, db, dk, coefficients_response)
         END IF
         IF (.NOT. PRESENT(soft_response) .AND. .NOT. PRESENT(gradient_response)) RETURN
         block = qs_upf_inverse_block_size(frame)
         ALLOCATE (soft(block, nao), gradient(block, nao, 3), ds(block, nao), dg(block, nao, 3))
         DO lo = 1, npoint, block
            hi = MIN(npoint, lo + block - 1)
            m = hi - lo + 1
            CALL qs_upf_inverse_evaluate(frame, frame%points(:, lo:hi), soft(:m, :), gradient(:m, :, :), &
                                         ds(:m, :), dg(:m, :, :), point_response(:, lo:hi), atom_response, &
                                         cell_response, reduced_k_response, coefficients_response)
            IF (PRESENT(soft_response)) soft_response(lo:hi, :) = ds(:m, :)
            IF (PRESENT(gradient_response)) gradient_response(lo:hi, :, :) = dg(:m, :, :)
         END DO
         RETURN
      END IF
      ALLOCATE (dbeta(npoint, nproj), ddelta(npoint, nproj), dchi(npoint, nao), dk(nproj, nproj), db(nproj, nao))
      IF (PRESENT(gradient_response)) THEN
         ALLOCATE (dgd(npoint, nproj, 3), dgc(npoint, nao, 3))
      END IF
      IF (PRESENT(gradient_response)) THEN
         CALL defining_responses(frame, point_response, atom_response, cell_response, reduced_k_response, &
                                 dbeta, ddelta, dchi, dgc, dgd)
      ELSE
         CALL defining_responses(frame, point_response, atom_response, cell_response, reduced_k_response, dbeta, ddelta, dchi)
      END IF
      IF (frame%atom_local) THEN
         CALL atomic_coefficients(frame, db, coefficients_response, atom_response, cell_response, reduced_k_response)
      ELSE
         CALL upf_inverse_pair_response(frame%beta, frame%delta, frame%weights, dbeta, ddelta, &
                                        weights_response, dk, frame%point_comm)
         CALL upf_inverse_pair_response(frame%beta, frame%gaussian, frame%weights, dbeta, dchi, &
                                        weights_response, db, frame%point_comm)
         CALL upf_inverse_project_response(frame%inverse, frame%coefficients, db, dk, coefficients_response)
      END IF
      IF (PRESENT(soft_response)) THEN
         CALL upf_inverse_basis_response(dchi, frame%delta, ddelta, frame%coefficients, &
                                         coefficients_response, soft_response)
      END IF
      IF (PRESENT(gradient_response)) THEN
         DO axis = 1, 3
            CALL upf_inverse_basis_response(dgc(:, :, axis), frame%delta_gradient(:, :, axis), dgd(:, :, axis), &
                                            frame%coefficients, coefficients_response, gradient_response(:, :, axis))
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_response

! **************************************************************************************************
!> \brief Responses of the original defining fields, shared by forward and adjoint projection.
!> \param frame ...
!> \param point_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param reduced_k_response ...
!> \param dbeta ...
!> \param ddelta ...
!> \param dchi ...
!> \param gaussian_gradient_response Optional physical Gaussian-gradient response.
!> \param delta_gradient_response Optional physical difference-gradient response.
! **************************************************************************************************
   SUBROUTINE defining_responses(frame, point_response, atom_response, cell_response, reduced_k_response, &
                                 dbeta, ddelta, dchi, gaussian_gradient_response, delta_gradient_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      REAL(dp), INTENT(IN)                               :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), INTENT(OUT)                           :: dbeta(:, :), ddelta(:, :), dchi(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL :: gaussian_gradient_response(:, :, :), &
         delta_gradient_response(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: beta(:, :), chi(:, :), delta(:, :), &
                                                            gc(:, :, :), gd(:, :, :)
      INTEGER                                            :: atom, center, first, ikind, last, nao, &
                                                            npoint, nproj
      LOGICAL                                            :: shared_response

      npoint = SIZE(frame%weights)
      nao = SIZE(frame%coefficients, 2)
      nproj = SIZE(frame%coefficients, 1)
      IF (.NOT. (PRESENT(gaussian_gradient_response) .EQV. PRESENT(delta_gradient_response))) THEN
         CPABORT("Inconsistent gradient response arguments")
      END IF
      IF (.NOT. (ALL(SHAPE(dbeta) == [npoint, nproj]) .AND. ALL(SHAPE(ddelta) == [npoint, nproj]))) THEN
         CPABORT("Invalid projector derivative dimensions")
      END IF
      CPASSERT(ALL(SHAPE(dchi) == [npoint, nao]))
      ALLOCATE (beta(npoint, nproj), delta(npoint, nproj), chi(npoint, nao))
      IF (PRESENT(gaussian_gradient_response)) THEN
         ALLOCATE (gc(npoint, nao, 3), gd(npoint, nproj, 3))
      END IF
      shared_response = ANY(point_response /= 0.0_dp) .OR. ANY(cell_response /= 0.0_dp) .OR. &
                        ANY(reduced_k_response /= 0.0_dp)
      DO atom = 1, SIZE(frame%bases)
         first = frame%ao_first(atom)
         last = frame%ao_last(atom)
         IF (.NOT. shared_response .AND. ALL(atom_response(:, atom) == 0.0_dp)) THEN
            dchi(:, first:last) = CMPLX(0.0_dp, 0.0_dp, dp)
            IF (PRESENT(gaussian_gradient_response)) gaussian_gradient_response(:, first:last, :) = CMPLX(0.0_dp, 0.0_dp, dp)
            CYCLE
         END IF
         IF (PRESENT(gaussian_gradient_response)) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points, frame%positions(:, atom), &
                                              frame%cell, frame%images, frame%reduced_k, chi(:, first:last), gc(:, first:last, :), &
                        dchi(:, first:last), gaussian_gradient_response(:, first:last, :), point_response, atom_response(:, atom), &
                                                cell_response, reduced_k_response)
         ELSE
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, frame%points, frame%positions(:, atom), &
                                                frame%cell, frame%images, frame%reduced_k, chi(:, first:last), &
                                                response=dchi(:, first:last), point_response=point_response, &
                                                center_response=atom_response(:, atom), cell_response=cell_response, &
                                                reduced_k_response=reduced_k_response)
         END IF
      END DO
      DO center = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(center)
         ikind = frame%center_kinds(center)
         first = frame%projector_first(center)
         last = frame%projector_last(center)
         IF (.NOT. shared_response .AND. ALL(atom_response(:, atom) == 0.0_dp)) THEN
            dbeta(:, first:last) = CMPLX(0.0_dp, 0.0_dp, dp)
            ddelta(:, first:last) = CMPLX(0.0_dp, 0.0_dp, dp)
            IF (PRESENT(gaussian_gradient_response)) delta_gradient_response(:, first:last, :) = CMPLX(0.0_dp, 0.0_dp, dp)
            CYCLE
         END IF
         CALL upf_radial_fields_periodic(frame%beta_cache(ikind), frame%points, frame%positions(:, atom), &
                                    frame%cell, frame%images, frame%reduced_k, beta(:, first:last), response=dbeta(:, first:last), &
                                         points_response=point_response, center_response=atom_response(:, atom), &
                                         cell_response=cell_response, reduced_k_response=reduced_k_response)
         IF (PRESENT(gaussian_gradient_response)) THEN
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), frame%points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, delta(:, first:last), gd(:, first:last, :), &
                         ddelta(:, first:last), delta_gradient_response(:, first:last, :), point_response, atom_response(:, atom), &
                                            cell_response, reduced_k_response)
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(ikind), frame%points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, delta(:, first:last), &
                                            response=ddelta(:, first:last), points_response=point_response, &
                                            center_response=atom_response(:, atom), cell_response=cell_response, &
                                            reduced_k_response=reduced_k_response)
         END IF
      END DO
   END SUBROUTINE defining_responses

! **************************************************************************************************
!> \brief Pull a replicated real-energy coefficient covector back through the defining projection.
!>        The RI owner sums all blocks and both orbital contributions before this call. The full
!>        inverse uses K**H*GB=GW and GK=-GB*W**H. Atom-local hard projectors are fixed radial
!>        operators, so their Gaussian-overlap covector is GW and their radial-K response is zero.
!> \param frame Original prepared frame in the native AO/projector order.
!> \param coefficients_covector Replicated GW with pairing Re sum(conjg(GW)*dW).
!> \param beta_gaussian_covector New GB for the original Gaussian overlaps.
!> \param beta_delta_covector New GK for the full coupling, zero for the atom-local formulation.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_projection_adjoint(frame, coefficients_covector, &
                                                beta_gaussian_covector, beta_delta_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(IN)                            :: coefficients_covector(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: beta_gaussian_covector(:, :), &
                                                            beta_delta_covector(:, :)

      INTEGER                                            :: nproj

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(ALL(SHAPE(coefficients_covector) == SHAPE(frame%coefficients)))
      nproj = SIZE(frame%coefficients, 1)
      ALLOCATE (beta_gaussian_covector, MOLD=frame%coefficients)
      ALLOCATE (beta_delta_covector(nproj, nproj))
      IF (frame%atom_local) THEN
         beta_gaussian_covector(:, :) = coefficients_covector
         beta_delta_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      ELSE
         CALL upf_inverse_project_adjoint(frame%inverse, frame%coefficients, coefficients_covector, &
                                          beta_gaussian_covector, beta_delta_covector)
      END IF
   END SUBROUTINE qs_upf_inverse_projection_adjoint

! **************************************************************************************************
!> \brief Contract defining-projection covectors with a physical geometry or Bloch response.
!>        GB and GK are prepared once, then reused for different directions without another LU
!>        solve. The general inverse retains every original field, image and measure term and
!>        reduces the local real scalar once. The atom-local analytic overlaps are replicated
!>        and need no additional reduction. Native occupation or mesh factors are already in G.
!> \param frame Original prepared frame, including its defining points and integration measure.
!> \param beta_gaussian_covector Replicated GB from qs_upf_inverse_projection_adjoint.
!> \param beta_delta_covector Replicated GK from the same frame.
!> \param point_response Motion of the original defining points.
!> \param atom_response Physical motion of all native atoms and Gaussian centers.
!> \param cell_response Cartesian lattice response.
!> \param reduced_k_response Response of the reduced Bloch vector.
!> \param weights_response Response of the original local measure.
!> \param response Replicated real-energy response through W, excluding explicit RI field terms.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_projection_contract(frame, beta_gaussian_covector, beta_delta_covector, &
                                                 point_response, atom_response, cell_response, reduced_k_response, &
                                                 weights_response, response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      COMPLEX(dp), INTENT(IN)                            :: beta_gaussian_covector(:, :), &
                                                            beta_delta_covector(:, :)
      REAL(dp), INTENT(IN) :: point_response(:, :), atom_response(:, :), cell_response(3, 3), &
         reduced_k_response(3), weights_response(:)
      REAL(dp), INTENT(OUT)                              :: response

      COMPLEX(dp), ALLOCATABLE                           :: db(:, :), dbeta(:, :), dchi(:, :), &
                                                            ddelta(:, :), dk(:, :), overlaps(:, :)
      INTEGER                                            :: nao, npoint, nproj

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      nproj = SIZE(frame%coefficients, 1)
      nao = SIZE(frame%coefficients, 2)
      npoint = SIZE(frame%weights)
      CPASSERT(ALL(SHAPE(beta_gaussian_covector) == [nproj, nao]))
      CPASSERT(ALL(SHAPE(beta_delta_covector) == [nproj, nproj]))
      CPASSERT(ALL(SHAPE(point_response) == SHAPE(frame%points)))
      CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
      CPASSERT(SIZE(weights_response) == npoint)
      ALLOCATE (db(nproj, nao))
      IF (frame%atom_local) THEN
         CPASSERT(ALL(beta_delta_covector == CMPLX(0.0_dp, 0.0_dp, dp)))
         ALLOCATE (overlaps(nproj, nao))
         CALL atomic_coefficients(frame, overlaps, db, atom_response, cell_response, reduced_k_response)
         response = REAL(SUM(CONJG(beta_gaussian_covector)*db), dp)
      ELSE IF (.NOT. frame%fields_stored .OR. ALLOCATED(frame%defining_atom_grids)) THEN
         ALLOCATE (dk(nproj, nproj))
         CALL defining_pairs(frame, coupling_response=dk, overlaps_response=db, point_response=point_response, &
                             atom_response=atom_response, cell_response=cell_response, &
                             reduced_k_response=reduced_k_response, weights_response=weights_response)
         response = REAL(SUM(CONJG(beta_gaussian_covector)*db) + SUM(CONJG(beta_delta_covector)*dk), dp)
      ELSE
         ALLOCATE (dbeta(npoint, nproj), ddelta(npoint, nproj), dchi(npoint, nao), dk(nproj, nproj))
         CALL defining_responses(frame, point_response, atom_response, cell_response, reduced_k_response, dbeta, ddelta, dchi)
         CALL upf_inverse_pair_response(frame%beta, frame%gaussian, frame%weights, dbeta, dchi, weights_response, db)
         CALL upf_inverse_pair_response(frame%beta, frame%delta, frame%weights, dbeta, ddelta, weights_response, dk)
         response = REAL(SUM(CONJG(beta_gaussian_covector)*db) + SUM(CONJG(beta_delta_covector)*dk), dp)
         CALL frame%point_comm%sum(response)
      END IF
   END SUBROUTINE qs_upf_inverse_projection_contract

! **************************************************************************************************
!> \brief Release owned fields and borrowed basis pointers before destroying their KS environment.
!> \param frame ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_release(frame)
      TYPE(qs_upf_inverse_type), INTENT(INOUT)           :: frame

      TYPE(qs_upf_inverse_type)                          :: empty

      frame = empty
   END SUBROUTINE qs_upf_inverse_release

END MODULE qs_upf_inverse

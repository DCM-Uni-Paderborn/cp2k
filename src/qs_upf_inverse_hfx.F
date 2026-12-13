!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Localized corrections to native Gaussian RI transition integrals.
!>        Each original difference field is paired with the complete soft-plus-Gaussian field.
!>        This retains products between different centers, without a spatial partition or taper.
!>        The RI owner supplies its Gaussian shell, AO block and image coordinates. Its metric,
!>        conditioning, occupations and exchange interaction are not changed here.
! **************************************************************************************************
MODULE qs_upf_inverse_hfx
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE dbt_api,                         ONLY: dbt_finalize,&
                                              dbt_get_block,&
                                              dbt_get_info,&
                                              dbt_get_stored_coordinates,&
                                              dbt_put_block,&
                                              dbt_type
   USE gaussian_basis_fields,           ONLY: gaussian_basis_fields_periodic,&
                                              gaussian_basis_workspace_type
   USE gaussian_coulomb_fields,         ONLY: gaussian_coulomb_fields_evaluate,&
                                              gaussian_coulomb_fields_evaluate_batch,&
                                              gaussian_coulomb_fields_init,&
                                              gaussian_coulomb_fields_periodic,&
                                              gaussian_coulomb_fields_prepare,&
                                              gaussian_coulomb_fields_screen,&
                                              gaussian_coulomb_fields_truncate,&
                                              gaussian_coulomb_fields_type
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_id,&
                                              do_potential_long,&
                                              do_potential_short,&
                                              do_potential_truncated
   USE integral_library_types,          ONLY: coulomb_operator_type,&
                                              cutoff_screen_factor
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi,&
                                              twopi
   USE mathlib,                         ONLY: inv_3x3
   USE paw_onecenter,                   ONLY: paw_valence_augmentation_init
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_atomic_overlap
   USE qs_upf_inverse_lattice,          ONLY: qs_upf_inverse_lattice_delta_fields,&
                                              qs_upf_inverse_lattice_field_adjoint,&
                                              qs_upf_inverse_lattice_fields,&
                                              qs_upf_inverse_lattice_gaussian_adjoint,&
                                              qs_upf_inverse_lattice_geometry_adjoint,&
                                              qs_upf_inverse_lattice_intersects
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_type
   USE upf_inverse_exchange,            ONLY: upf_inverse_exchange_augmentation
   USE upf_radial_fields,               ONLY: upf_radial_fields_periodic
   USE upf_types,                       ONLY: upf_radial_weights
   USE uspp_augmentation,               ONLY: uspp_augmentation_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: qs_upf_inverse_hfx_center, qs_upf_inverse_hfx_tensor, qs_upf_inverse_hfx_contract
   PUBLIC :: qs_upf_inverse_hfx_center_adjoint, qs_upf_inverse_hfx_lattice_center
   PUBLIC :: qs_upf_inverse_hfx_lattice_center_adjoint
   PUBLIC :: qs_upf_inverse_hfx_lattice_tensor, qs_upf_inverse_hfx_lattice_gradient
   PUBLIC :: qs_upf_inverse_hfx_lattice_centers, qs_upf_inverse_hfx_lattice_adjoint
   PUBLIC :: qs_upf_inverse_hfx_tensor_adjoint
   PUBLIC :: qs_upf_inverse_hfx_gamma_images

   INTEGER, PARAMETER :: max_cached_potential_words = 16*1024**2
   INTEGER, PARAMETER :: max_cached_lattice_field_words = 16*1024**2
   INTEGER, PARAMETER :: max_cached_lattice_potentials = 32749
   INTEGER, PARAMETER :: max_cached_lattice_moments = 524287

   ! Scratch fields are recomputed at every radial row and retained only within one center call.
   TYPE inverse_field_workspace_type
      TYPE(gaussian_basis_workspace_type), ALLOCATABLE :: gaussian(:)
      COMPLEX(dp), ALLOCATABLE :: delta(:, :), ddelta(:, :), single_delta(:, :), single_ddelta(:, :), &
                                  phi(:, :), dphi(:, :)
      COMPLEX(dp), ALLOCATABLE :: delta_gradient(:, :, :), delta_cell_gradient(:, :, :, :), &
                                  phi_gradient(:, :, :), phi_cell_gradient(:, :, :, :), &
                                  gaussian_gradient(:, :, :), gaussian_cell_gradient(:, :, :, :)
   END TYPE inverse_field_workspace_type

   ! Relative-image projector overlaps and orbital fields do not depend on the auxiliary Gaussian shell.
   ! Each entry lives only within one physical image, AO block pair and geometry call.
   TYPE lattice_overlap_type
      COMPLEX(dp), ALLOCATABLE :: left(:, :), right(:, :), dleft(:, :), dright(:, :)
      COMPLEX(dp), ALLOCATABLE :: cl(:, :, :), cr(:, :, :), delta(:, :, :), fcl(:, :, :), fcr(:, :, :)
      ! Pure Gaussian fields have a different meaning from the complete soft fields above.
      COMPLEX(dp), ALLOCATABLE :: gaussian_left(:, :, :), gaussian_right(:, :, :)
      COMPLEX(dp), ALLOCATABLE :: gradient_left(:, :, :, :), gradient_right(:, :, :, :)
      INTEGER, ALLOCATABLE :: support_left(:), support_right(:)
      INTEGER, POINTER :: field_budget => NULL()
   END TYPE lattice_overlap_type

   TYPE transition_potential_type
      INTEGER :: shape(3) = 0
      LOGICAL :: zero_values = .FALSE.
      REAL(dp), ALLOCATABLE :: values(:, :, :), gradient(:, :, :, :), cell_gradient(:, :, :, :, :)
   END TYPE transition_potential_type

   ! Original Q integrals and auxiliary potentials are independent of the AO block and its coefficients.
   ! Entries belong to one geometry, auxiliary shell and tensor/adjoint assembly.
   TYPE transition_augmentation_type
      REAL(dp), ALLOCATABLE :: values(:, :, :), gradient(:, :, :, :), cell_gradient(:, :, :, :, :)
      TYPE(transition_potential_type), ALLOCATABLE :: potential_fields
      INTEGER, POINTER :: potential_budget => NULL()
   END TYPE transition_augmentation_type

   TYPE lattice_potential_entry_type
      INTEGER :: key(6) = 0
      TYPE(transition_augmentation_type) :: integrals
   END TYPE lattice_potential_entry_type

   TYPE lattice_projection_entry_type
      INTEGER :: key(5) = 0
      COMPLEX(dp), ALLOCATABLE :: values(:, :, :)
   END TYPE lattice_projection_entry_type

   TYPE linear_moment_type
      COMPLEX(dp), ALLOCATABLE :: values(:, :, :)
   END TYPE linear_moment_type

   TYPE lattice_moment_entry_type
      INTEGER :: key(11) = 0
      TYPE(linear_moment_type) :: integrals
   END TYPE lattice_moment_entry_type

   ! Fixed-geometry moments retain the complete soft fields and coupled inverse coefficients.
   TYPE lattice_moment_cache_type
      TYPE(lattice_moment_entry_type), ALLOCATABLE :: entries(:)
      INTEGER :: remaining_words = 0, entry_count = 0
   END TYPE lattice_moment_cache_type

   ! Original own-center difference fields are rigid on the moving atomic quadrature.
   TYPE radial_difference_fields_type
      REAL(dp), ALLOCATABLE :: radii(:), directions(:, :)
      COMPLEX(dp), ALLOCATABLE :: values(:, :, :)
   END TYPE radial_difference_fields_type

   ! The assembly fixes the geometry, auxiliary shells, interaction and quadratures.
   ! Reuse exact fields and Q integrals across AO pairs and images within one payload budget.
   TYPE lattice_potential_cache_type
      TYPE(lattice_potential_entry_type), ALLOCATABLE :: entries(:)
      TYPE(lattice_projection_entry_type), ALLOCATABLE :: projections(:)
      TYPE(lattice_moment_cache_type) :: moments
      TYPE(radial_difference_fields_type), ALLOCATABLE :: radial_fields(:)
      INTEGER, POINTER :: auxiliary_images(:, :) => NULL()
      INTEGER, POINTER :: site_images(:, :) => NULL()
      INTEGER :: natom = 0
      ! Reserve the small Q tables independently of the larger point-potential arrays.
      INTEGER :: remaining_words = max_cached_potential_words/8
      INTEGER :: potential_words = max_cached_potential_words - max_cached_potential_words/8
      INTEGER :: entry_count = 0
      INTEGER :: projection_count = 0
   END TYPE lattice_potential_cache_type

CONTAINS

! **************************************************************************************************
!> \brief Auxiliary images covering the native fitting range and original localized transition support.
!>        Each original center contributes once in the reference cell. Its localized integral
!>        uses the summed auxiliary field. These bounds follow the same physical interaction
!>        range as native Gaussian integrals and retain original Q or PAW valence support.
!>        Forward and geometry contractions use the same integer images at a fixed geometry.
!> \param frame Original Gamma reconstruction and physical cell.
!> \param kinds Original radial datasets.
!> \param augmentation Supplied USPP Q, distinct from PAW valence transitions.
!> \param auxiliary_bases Native RI bases in atom order with their native screening radii.
!> \param metric Native overlap, erfc or truncated fitting interaction, with its prescribed range.
!> \param images Fixed auxiliary translations, including zero.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_gamma_images(frame, kinds, augmentation, auxiliary_bases, metric, images)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      TYPE(coulomb_operator_type), INTENT(IN)            :: metric
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: images(:, :)

      INTEGER                                            :: atom, axis, center, image, ix, iy, iz, &
                                                            kind, lower(3), upper(3)
      REAL(dp) :: fractional(3), interaction_range, inverse_cell(3, 3), lower_real(3), margin, &
         radius, reach, support, upper_real(3)
      TYPE(uspp_augmentation_type), ALLOCATABLE          :: paw_augmentation(:)

      CPASSERT(ALL(frame%reduced_k == 0.0_dp))
      CPASSERT(SIZE(auxiliary_bases) == SIZE(frame%positions, 2))
      CPASSERT(SIZE(augmentation) == SIZE(kinds))
      IF (ALL(frame%periodicity == 0)) THEN
         ALLOCATE (images(3, 1))
         images = 0
         RETURN
      END IF
      SELECT CASE (metric%potential_type)
      CASE (do_potential_short)
         CPASSERT(metric%omega > 0.0_dp .AND. metric%cutoff_radius > 0.0_dp)
         interaction_range = cutoff_screen_factor*metric%cutoff_radius
      CASE (do_potential_truncated)
         CPASSERT(metric%cutoff_radius > 0.0_dp)
         interaction_range = cutoff_screen_factor*metric%cutoff_radius
      CASE (do_potential_id)
         ! The overlap field has the native auxiliary Gaussian range.
         interaction_range = 0.0_dp
         DO atom = 1, SIZE(auxiliary_bases)
            CPASSERT(auxiliary_bases(atom)%gto_basis_set%kind_radius > 0.0_dp)
         END DO
      CASE DEFAULT
         CPABORT("Periodic Gamma UPF fitting requires erfc, truncated Coulomb or identity")
      END SELECT
      inverse_cell = inv_3x3(frame%cell)
      CALL prepare_paw_transitions(kinds, frame, paw_augmentation)
      lower_real = 0.0_dp
      upper_real = 0.0_dp
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         support = MAX(frame%delta_cache(kind)%radius, augmentation(kind)%realspace_radius, &
                       paw_augmentation(kind)%realspace_radius)
         DO atom = 1, SIZE(auxiliary_bases)
            radius = support + auxiliary_bases(atom)%gto_basis_set%kind_radius + &
                     interaction_range
            fractional = MATMUL(inverse_cell, &
                                frame%positions(:, frame%center_atoms(center)) - frame%positions(:, atom))
            DO axis = 1, 3
               IF (frame%periodicity(axis) == 0) CYCLE
               reach = radius*NORM2(inverse_cell(axis, :))
               margin = 32.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, ABS(fractional(axis)), reach)
               lower_real(axis) = MIN(lower_real(axis), fractional(axis) - reach - margin)
               upper_real(axis) = MAX(upper_real(axis), fractional(axis) + reach + margin)
            END DO
         END DO
      END DO
      lower = FLOOR(lower_real)
      upper = CEILING(upper_real)
      ALLOCATE (images(3, PRODUCT(upper - lower + 1)))
      image = 0
      DO iz = lower(3), upper(3)
         DO iy = lower(2), upper(2)
            DO ix = lower(1), upper(1)
               image = image + 1
               images(:, image) = [ix, iy, iz]
            END DO
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_hfx_gamma_images

! **************************************************************************************************
!> \brief Add original transition corrections to physical AO image tensors before local RI fitting.
!>        Auxiliary sites are stacked by cell and then by atom, in the native RI order. AO images
!>        retain the supplied order. Reconstruction images are summed before any owner filtering.
!>        The common frame supplies original radial fields and geometry, never its Bloch-summed W.
!>        General INVERSE uses the supplied full W_Q and dW_Q. For each AO translation it omits
!>        centers whose two relative coefficient translations are absent from the retained domain.
!>        It does not change that domain or the fitting domain, apply a Bloch phase or exchange weight.
!> \param frame Original basis and geometry for DIRECT, INVERSE_1C or general INVERSE.
!> \param kinds ...
!> \param augmentation ...
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images Integer RI cells in native stacked order.
!> \param ao_images Integer right AO cells corresponding to tensors.
!> \param center_images Original reconstruction cells.
!> \param tensors Unfiltered (RI,AO0,AOR) tensors, including initially absent Gaussian blocks.
!> \param responses Optional matching integral response tensors.
!> \param atom_response Motion of the unshifted physical atoms and their RI centers.
!> \param cell_response Lattice-vector response at fixed integer cells and reduced k points.
!> \param metric Optional native RI interaction, Coulomb by default.
!> \param coefficient_images Coupled physical translations, required for general INVERSE.
!> \param coupled_coefficients Full projector/AO W_Q in coefficient-image order.
!> \param coupled_response Complete coupled dW_Q, required for a general inverse response.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_tensor(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                ao_images, center_images, tensors, responses, atom_response, &
                                                cell_response, metric, &
                                                coefficient_images, coupled_coefficients, coupled_response, native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN), TARGET                        :: auxiliary_images(:, :)
      INTEGER, INTENT(IN)                                :: ao_images(:, :), center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensors(:)
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: responses(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: native_cell_shifts(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: factor_response(:), factors(:)
      INTEGER                                            :: atom, image, natom, nsite, site
      INTEGER, ALLOCATABLE                               :: selected_centers(:, :)
      REAL(dp), ALLOCATABLE                              :: position_response(:, :), positions(:, :)
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(lattice_potential_cache_type), TARGET         :: lattice_potentials

      CALL check_coupled_lattice(frame, coefficient_images, coupled_coefficients, coupled_response, PRESENT(responses))
      IF (PRESENT(native_cell_shifts)) THEN
         CPASSERT(ALL(SHAPE(native_cell_shifts) == SHAPE(frame%positions)))
         CPASSERT(SIZE(native_cell_shifts, 2) > 0)
         IF (ANY(native_cell_shifts /= SPREAD(native_cell_shifts(:, 1), 2, SIZE(native_cell_shifts, 2)))) THEN
            CALL native_lattice_tensor(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, &
                                       center_images, tensors, responses, atom_response, cell_response, metric, &
                                       coefficient_images, coupled_coefficients, coupled_response, native_cell_shifts)
            RETURN
         END IF
      END IF
      natom = SIZE(frame%positions, 2)
      CPASSERT(SIZE(auxiliary_bases) == natom)
      CPASSERT(SIZE(auxiliary_images, 1) == 3 .AND. SIZE(auxiliary_images, 2) > 0)
      CPASSERT(SIZE(ao_images, 1) == 3 .AND. SIZE(ao_images, 2) == SIZE(tensors))
      CPASSERT(SIZE(center_images, 1) == 3 .AND. SIZE(center_images, 2) > 0)
      CPASSERT(SIZE(tensors) > 0)
      IF (.NOT. (ALL(auxiliary_images*SPREAD(frame%periodicity, 2, SIZE(auxiliary_images, 2)) == auxiliary_images))) THEN
         CPABORT("Auxiliary images violate the periodicity")
      END IF
      CPASSERT(ALL(ao_images*SPREAD(frame%periodicity, 2, SIZE(ao_images, 2)) == ao_images))
      IF (PRESENT(responses)) THEN
         CPASSERT(SIZE(responses) == SIZE(tensors))
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
      ELSE
         CPASSERT(.NOT. PRESENT(atom_response) .AND. .NOT. PRESENT(cell_response))
      END IF
      nsite = natom*SIZE(auxiliary_images, 2)
      lattice_potentials%natom = natom
      lattice_potentials%auxiliary_images => auxiliary_images
      IF (.NOT. frame%direct .AND. .NOT. PRESENT(responses)) THEN
         ! Share the original payload bound between Q tables, point fields and integrated moments.
         lattice_potentials%moments%remaining_words = max_cached_potential_words/2
         lattice_potentials%potential_words = max_cached_potential_words - lattice_potentials%remaining_words - &
                                              lattice_potentials%moments%remaining_words
      END IF
      ALLOCATE (bases(nsite), positions(3, nsite), factors(nsite))
      factors = CMPLX(1.0_dp, 0.0_dp, dp)
      IF (PRESENT(responses)) THEN
         ALLOCATE (position_response(3, nsite), factor_response(nsite))
         factor_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      DO image = 1, SIZE(auxiliary_images, 2)
      DO atom = 1, natom
         site = (image - 1)*natom + atom
         bases(site)%gto_basis_set => auxiliary_bases(atom)%gto_basis_set
         positions(:, site) = frame%positions(:, atom) + MATMUL(frame%cell, REAL(auxiliary_images(:, image), dp))
         IF (PRESENT(responses)) THEN
            position_response(:, site) = atom_response(:, atom) + MATMUL(cell_response, REAL(auxiliary_images(:, image), dp))
         END IF
      END DO
      END DO
      DO image = 1, SIZE(tensors)
         IF (frame%atom_local) THEN
            ALLOCATE (selected_centers, SOURCE=center_images)
         ELSE
            CALL lattice_center_subset(center_images, coefficient_images, ao_images(:, image), selected_centers)
         END IF
         IF (SIZE(selected_centers, 2) == 0) THEN
            DEALLOCATE (selected_centers)
            CYCLE
         END IF
         IF (PRESENT(responses)) THEN
            CALL qs_upf_inverse_hfx_tensor(frame, frame, kinds, augmentation, bases, positions, factors, selected_centers, &
                                           tensors(image), response_real=responses(image), &
                                           atom_response=atom_response, cell_response=cell_response, &
                                           auxiliary_positions_response=position_response, &
                                           auxiliary_factors_response=factor_response, ao_image=ao_images(:, image), &
                                           metric=metric, &
                                           coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                           coupled_response=coupled_response, shared_potentials=lattice_potentials)
         ELSE
            CALL qs_upf_inverse_hfx_tensor(frame, frame, kinds, augmentation, bases, positions, factors, selected_centers, &
                                           tensors(image), ao_image=ao_images(:, image), metric=metric, &
                                           coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                           coupled_response=coupled_response, shared_potentials=lattice_potentials)
         END IF
         DEALLOCATE (selected_centers)
      END DO
   END SUBROUTINE qs_upf_inverse_hfx_lattice_tensor

! **************************************************************************************************
!> \brief Partition AO columns by their integer native-to-original coordinate shift.
!>        Masks can cut through native tensor blocks without changing their ownership.
!> \param frame Original Gaussian column ranges.
!> \param shifts Native folding vectors, indexed (axis,atom).
!> \param groups Distinct folding vectors in first-atom order.
!> \param masks AO columns in each group.
! **************************************************************************************************
   SUBROUTINE native_shift_groups(frame, shifts, groups, masks)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: shifts(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: groups(:, :)
      LOGICAL, ALLOCATABLE, INTENT(OUT)                  :: masks(:, :)

      INTEGER                                            :: atom, group, ngroup
      INTEGER, ALLOCATABLE                               :: retained_groups(:, :)

      CPASSERT(ALL(SHAPE(shifts) == SHAPE(frame%positions)))
      CPASSERT(SIZE(shifts, 2) > 0)
      CPASSERT(ALL(shifts*SPREAD(frame%periodicity, 2, SIZE(shifts, 2)) == shifts))
      ALLOCATE (groups(3, SIZE(shifts, 2)))
      ngroup = 0
      DO atom = 1, SIZE(shifts, 2)
         DO group = 1, ngroup
            IF (ALL(groups(:, group) == shifts(:, atom))) EXIT
         END DO
         IF (group > ngroup) THEN
            ngroup = group
            groups(:, group) = shifts(:, atom)
         END IF
      END DO
      ALLOCATE (retained_groups, SOURCE=groups(:, :ngroup))
      CALL MOVE_ALLOC(retained_groups, groups)
      ALLOCATE (masks(SIZE(frame%coefficients, 2), ngroup), SOURCE=.FALSE.)
      DO atom = 1, SIZE(shifts, 2)
         DO group = 1, ngroup
            IF (ALL(groups(:, group) == shifts(:, atom))) EXIT
         END DO
         masks(frame%ao_first(atom):frame%ao_last(atom), group) = .TRUE.
      END DO
   END SUBROUTINE native_shift_groups

! **************************************************************************************************
!> \brief Original reconstruction images for one converted physical AO translation.
!> \param frame Original reconstruction.
!> \param centers Retained atom-local reconstruction images.
!> \param coefficient_images General inverse coefficient domain.
!> \param image Original-coordinate right AO translation.
!> \param selected Exact active reconstruction image sequence.
! **************************************************************************************************
   SUBROUTINE native_center_images(frame, centers, coefficient_images, image, selected)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: centers(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      INTEGER, INTENT(IN)                                :: image(3)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: selected(:, :)

      INTEGER, ALLOCATABLE                               :: all_centers(:, :)

      IF (frame%atom_local) THEN
         ALLOCATE (selected, SOURCE=centers)
      ELSE
         CPASSERT(PRESENT(coefficient_images))
         CALL qs_upf_inverse_hfx_lattice_centers(coefficient_images, RESHAPE(image, [3, 1]), all_centers)
         CALL lattice_center_subset(all_centers, coefficient_images, image, selected)
      END IF
   END SUBROUTINE native_center_images

! **************************************************************************************************
!> \brief Native folded RI tensors evaluated with original-coordinate inverse fields.
!>        For left AO A, right AO B and auxiliary C use R+nA-nB and S+nA-nC.
!>        One fixed first-AO shift shares auxiliary fields across all compatible AO columns.
!>        The masks retain arbitrary native blocking, including mixed-atom blocks.
!> \param frame Original reconstruction and physical coefficients.
!> \param kinds Original kinds.
!> \param augmentation Original transition data.
!> \param auxiliary_bases Native atom-ordered RI bases.
!> \param auxiliary_images Native RI translations.
!> \param ao_images Native AO translations.
!> \param center_images Retained atom-local reconstruction images.
!> \param tensors Native distributed tensors to increment.
!> \param responses Matching optional geometry tensors.
!> \param atom_response Original Cartesian atom motion.
!> \param cell_response Physical lattice motion.
!> \param metric Original fitting interaction.
!> \param coefficient_images Original coupled coefficient domain.
!> \param coupled_coefficients Original physical inverse coefficients.
!> \param coupled_response Their matching geometry response.
!> \param shifts Native atom folding vectors.
! **************************************************************************************************
   SUBROUTINE native_lattice_tensor(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, &
                                    center_images, tensors, responses, atom_response, cell_response, metric, &
                                    coefficient_images, coupled_coefficients, coupled_response, shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensors(:)
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: responses(:)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      INTEGER, INTENT(IN)                                :: shifts(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: factor_response(:), factors(:)
      INTEGER                                            :: atom, first, image, last, natom, nsite, &
                                                            physical_image(3), ri_image, site
      INTEGER, ALLOCATABLE                               :: groups(:, :), selected(:, :)
      INTEGER, ALLOCATABLE, TARGET                       :: site_images(:, :)
      LOGICAL, ALLOCATABLE                               :: masks(:, :), pair_mask(:, :)
      REAL(dp), ALLOCATABLE                              :: position_response(:, :), positions(:, :)
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(lattice_potential_cache_type), TARGET         :: cache

      CALL native_shift_groups(frame, shifts, groups, masks)
      natom = SIZE(shifts, 2)
      nsite = natom*SIZE(auxiliary_images, 2)
      CPASSERT(SIZE(auxiliary_bases) == natom)
      CPASSERT(SIZE(ao_images, 2) == SIZE(tensors))
      ALLOCATE (bases(nsite), positions(3, nsite), factors(nsite), site_images(3, nsite), pair_mask(SIZE(masks, 1), 2))
      factors = CMPLX(1.0_dp, 0.0_dp, dp)
      IF (PRESENT(responses)) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(SIZE(responses) == SIZE(tensors))
         ALLOCATE (position_response(3, nsite), factor_response(nsite))
         factor_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      DO first = 1, SIZE(groups, 2)
         cache = lattice_potential_cache_type()
         cache%natom = natom
         cache%site_images => site_images
         IF (.NOT. frame%direct .AND. .NOT. PRESENT(responses)) THEN
            cache%moments%remaining_words = max_cached_potential_words/2
            cache%potential_words = max_cached_potential_words - cache%remaining_words - cache%moments%remaining_words
         END IF
         pair_mask(:, 1) = masks(:, first)
         DO ri_image = 1, SIZE(auxiliary_images, 2)
         DO atom = 1, natom
            site = (ri_image - 1)*natom + atom
            bases(site)%gto_basis_set => auxiliary_bases(atom)%gto_basis_set
            site_images(:, site) = auxiliary_images(:, ri_image) + groups(:, first) - shifts(:, atom)
            positions(:, site) = frame%positions(:, atom) + MATMUL(frame%cell, REAL(site_images(:, site), dp))
            IF (PRESENT(responses)) THEN
               position_response(:, site) = atom_response(:, atom) + MATMUL(cell_response, REAL(site_images(:, site), dp))
            END IF
         END DO
         END DO
         DO last = 1, SIZE(groups, 2)
            pair_mask(:, 2) = masks(:, last)
            DO image = 1, SIZE(tensors)
               physical_image = ao_images(:, image) + groups(:, first) - groups(:, last)
               CALL native_center_images(frame, center_images, coefficient_images, physical_image, selected)
               IF (SIZE(selected, 2) == 0) CYCLE
               IF (PRESENT(responses)) THEN
                  CALL qs_upf_inverse_hfx_tensor(frame, frame, kinds, augmentation, bases, positions, factors, selected, &
                         tensors(image), response_real=responses(image), atom_response=atom_response, cell_response=cell_response, &
                                       auxiliary_positions_response=position_response, auxiliary_factors_response=factor_response, &
                                                 ao_image=physical_image, metric=metric, coefficient_images=coefficient_images, &
                                                 coupled_coefficients=coupled_coefficients, coupled_response=coupled_response, &
                                                 shared_potentials=cache, ao_mask=pair_mask)
               ELSE
                  CALL qs_upf_inverse_hfx_tensor(frame, frame, kinds, augmentation, bases, positions, factors, selected, &
                                    tensors(image), ao_image=physical_image, metric=metric, coefficient_images=coefficient_images, &
                                                 coupled_coefficients=coupled_coefficients, coupled_response=coupled_response, &
                                                 shared_potentials=cache, ao_mask=pair_mask)
               END IF
            END DO
         END DO
      END DO
   END SUBROUTINE native_lattice_tensor

! **************************************************************************************************
!> \brief Retain centers with a left or right coefficient block for one physical AO translation.
!>        Missing translations are fixed zeros, independent of coefficient values and geometry.
!>        The supplied order is preserved. Stored zero blocks remain part of the selection.
!> \param centers Supplied reconstruction images.
!> \param coefficient_images Retained physical coefficient translations.
!> \param ao_image Right AO translation relative to the left reference cell.
!> \param selected New exact subset of the supplied reconstruction images.
! **************************************************************************************************
   SUBROUTINE lattice_center_subset(centers, coefficient_images, ao_image, selected)
      INTEGER, INTENT(IN)                                :: centers(:, :), coefficient_images(:, :), &
                                                            ao_image(3)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: selected(:, :)

      INTEGER                                            :: center, image, n
      LOGICAL, ALLOCATABLE                               :: active(:)

      ALLOCATE (active(SIZE(centers, 2)))
      active = .FALSE.
      DO image = 1, SIZE(coefficient_images, 2)
         DO center = 1, SIZE(centers, 2)
            IF (ALL(centers(:, center) == -coefficient_images(:, image)) .OR. &
                ALL(centers(:, center) == ao_image - coefficient_images(:, image))) active(center) = .TRUE.
         END DO
      END DO
      ALLOCATE (selected(3, COUNT(active)))
      n = 0
      DO center = 1, SIZE(centers, 2)
         IF (.NOT. active(center)) CYCLE
         n = n + 1
         selected(:, n) = centers(:, center)
      END DO
   END SUBROUTINE lattice_center_subset

! **************************************************************************************************
!> \brief Enclose every retained reconstruction center for the left and right physical AO images.
!> \param coefficient_images Retained physical coefficient domain.
!> \param ao_images Right AO translations relative to the left reference cell.
!> \param center_images New rectangular enclosure of -D and R-D.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_centers(coefficient_images, ao_images, center_images)
      INTEGER, INTENT(IN)                                :: coefficient_images(:, :), ao_images(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: center_images(:, :)

      INTEGER                                            :: axis, image, ix, iy, iz, lower(3), &
                                                            upper(3)

      CPASSERT(SIZE(coefficient_images, 1) == 3 .AND. SIZE(coefficient_images, 2) > 0)
      CPASSERT(SIZE(ao_images, 1) == 3 .AND. SIZE(ao_images, 2) > 0)
      DO axis = 1, 3
         lower(axis) = MIN(-MAXVAL(coefficient_images(axis, :)), &
                           MINVAL(ao_images(axis, :)) - MAXVAL(coefficient_images(axis, :)))
         upper(axis) = MAX(-MINVAL(coefficient_images(axis, :)), &
                           MAXVAL(ao_images(axis, :)) - MINVAL(coefficient_images(axis, :)))
      END DO
      ALLOCATE (center_images(3, PRODUCT(upper - lower + 1)))
      image = 0
      DO iz = lower(3), upper(3)
      DO iy = lower(2), upper(2)
      DO ix = lower(1), upper(1)
         image = image + 1
         center_images(:, image) = [ix, iy, iz]
      END DO
      END DO
      END DO
   END SUBROUTINE qs_upf_inverse_hfx_lattice_centers

! **************************************************************************************************
!> \brief Transpose complete physical RI covectors into shared coefficients and explicit geometry.
!>        Outputs are replicated on the tensor communicator. Auxiliary centers follow their atoms
!>        and actual lattice translations. The caller reduces coefficient covectors across RI
!>        subgroups before differentiating their common defining quadrature. Native Gaussian,
!>        fitting-metric and bump derivatives are separate.
!> \param frame Original common physical geometry and reconstruction data.
!> \param kinds ...
!> \param augmentation ...
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images RI cells in the forward cell/atom ordering.
!> \param ao_images Right AO cells in covector ordering.
!> \param center_images Complete reconstruction centers used in the forward tensor.
!> \param covectors Complete native energy derivatives in (RI,AO0,AOR) order.
!> \param coefficient_images Retained shared physical coefficient domain.
!> \param coupled_coefficients Prepared common coefficient sequence.
!> \param coefficients_covector New derivative of the shared coefficient sequence.
!> \param atom_geometry New explicit positive native Cartesian energy gradient.
!> \param cell_geometry New explicit cell-vector gradient at fixed Cartesian atoms.
!> \param metric Optional native RI interaction, Coulomb by default.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                 ao_images, center_images, covectors, coefficient_images, &
                                                 coupled_coefficients, coefficients_covector, atom_geometry, cell_geometry, &
                                                 metric, native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN), TARGET                        :: auxiliary_images(:, :)
      INTEGER, INTENT(IN)                                :: ao_images(:, :), center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coefficients_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), cell_geometry(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: native_cell_shifts(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: factors(:), shared(:, :, :)
      INTEGER                                            :: atom, axis, image, natom, nsite, &
                                                            ri_image, site
      INTEGER, ALLOCATABLE                               :: active(:), selected_centers(:, :)
      REAL(dp)                                           :: local_cell(3, 3)
      REAL(dp), ALLOCATABLE                              :: local_atoms(:, :), &
                                                            local_auxiliary(:, :), positions(:, :)
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(lattice_potential_cache_type), TARGET         :: lattice_potentials

      CALL check_coupled_lattice(frame, coefficient_images, coupled_coefficients, derivatives=.FALSE.)
      IF (PRESENT(native_cell_shifts)) THEN
         CPASSERT(ALL(SHAPE(native_cell_shifts) == SHAPE(frame%positions)))
         CPASSERT(SIZE(native_cell_shifts, 2) > 0)
         IF (ANY(native_cell_shifts /= SPREAD(native_cell_shifts(:, 1), 2, SIZE(native_cell_shifts, 2)))) THEN
            CALL native_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, &
                                        center_images, covectors, coefficient_images, coupled_coefficients, &
                                        coefficients_covector, atom_geometry, cell_geometry, metric, native_cell_shifts)
            RETURN
         END IF
      END IF
      natom = SIZE(frame%positions, 2)
      CPASSERT(SIZE(auxiliary_bases) == natom)
      CPASSERT(SIZE(auxiliary_images, 1) == 3 .AND. SIZE(auxiliary_images, 2) > 0)
      CPASSERT(SIZE(ao_images, 1) == 3 .AND. SIZE(ao_images, 2) == SIZE(covectors))
      CPASSERT(SIZE(center_images, 1) == 3 .AND. SIZE(center_images, 2) > 0)
      CPASSERT(SIZE(covectors) > 0)
      CPASSERT(frame%atom_local .EQV. (.NOT. PRESENT(coefficients_covector)))
      IF (PRESENT(coefficients_covector)) THEN
         CPASSERT(PRESENT(coupled_coefficients))
         CPASSERT(ALL(SHAPE(coefficients_covector) == SHAPE(coupled_coefficients)))
      END IF
      CPASSERT(ALL(SHAPE(atom_geometry) == SHAPE(frame%positions)))
      IF (.NOT. ALL(auxiliary_images*SPREAD(frame%periodicity, 2, SIZE(auxiliary_images, 2)) == auxiliary_images)) THEN
         CPABORT("Auxiliary images violate the periodicity")
      END IF
      CPASSERT(ALL(ao_images*SPREAD(frame%periodicity, 2, SIZE(ao_images, 2)) == ao_images))
      nsite = natom*SIZE(auxiliary_images, 2)
      lattice_potentials%natom = natom
      lattice_potentials%auxiliary_images => auxiliary_images
      ALLOCATE (bases(nsite), positions(3, nsite), factors(nsite), active(SIZE(covectors)), &
                local_atoms(3, natom), local_auxiliary(3, nsite))
      IF (PRESENT(coefficients_covector)) ALLOCATE (shared, MOLD=coupled_coefficients)
      factors = CMPLX(1.0_dp, 0.0_dp, dp)
      DO image = 1, SIZE(auxiliary_images, 2)
      DO atom = 1, natom
         site = (image - 1)*natom + atom
         bases(site)%gto_basis_set => auxiliary_bases(atom)%gto_basis_set
         positions(:, site) = frame%positions(:, atom) + MATMUL(frame%cell, REAL(auxiliary_images(:, image), dp))
      END DO
      END DO
      CALL active_lattice_covectors(covectors, active)
      IF (PRESENT(coefficients_covector)) coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      DO image = 1, SIZE(covectors)
         IF (active(image) == 0) CYCLE
         IF (frame%atom_local) THEN
            ALLOCATE (selected_centers, SOURCE=center_images)
         ELSE
            CALL lattice_center_subset(center_images, coefficient_images, ao_images(:, image), selected_centers)
         END IF
         IF (SIZE(selected_centers, 2) == 0) THEN
            DEALLOCATE (selected_centers)
            CYCLE
         END IF
         CALL qs_upf_inverse_hfx_tensor_adjoint(frame, frame, kinds, augmentation, bases, positions, factors, &
                                                selected_centers, covectors(image), metric=metric, &
                                                atom_geometry=local_atoms, cell_geometry=local_cell, &
                                                auxiliary_geometry=local_auxiliary, ao_image=ao_images(:, image), &
                                                coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                                coupled_coefficients_covector=shared, shared_potentials=lattice_potentials, &
                                                owner_local=.TRUE.)
         DEALLOCATE (selected_centers)
         IF (PRESENT(coefficients_covector)) coefficients_covector(:, :, :) = coefficients_covector + shared
         atom_geometry(:, :) = atom_geometry + local_atoms
         cell_geometry(:, :) = cell_geometry + local_cell
         DO site = 1, nsite
            atom = MODULO(site - 1, natom) + 1
            ri_image = (site - 1)/natom + 1
            atom_geometry(:, atom) = atom_geometry(:, atom) + local_auxiliary(:, site)
            DO axis = 1, 3
               cell_geometry(axis, :) = cell_geometry(axis, :) &
                                        + local_auxiliary(axis, site)*REAL(auxiliary_images(:, ri_image), dp)
            END DO
         END DO
      END DO
      ! All images use the process grid checked by active_lattice_covectors.
      ! Accumulate auxiliary-center motion before reducing the complete geometry.
      IF (PRESENT(coefficients_covector)) CALL covectors(1)%pgrid%mp_comm_2d%sum(coefficients_covector)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(atom_geometry)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(cell_geometry)
   END SUBROUTINE qs_upf_inverse_hfx_lattice_adjoint

! **************************************************************************************************
!> \brief Transpose of the same folded RI image conversion, including physical geometry.
!>        Auxiliary motion uses S+nA-nC. Coupled W covectors retain their original image order.
!> \param frame Original physical reconstruction.
!> \param kinds Original kinds.
!> \param augmentation Original transition data.
!> \param auxiliary_bases Native atom-ordered RI bases.
!> \param auxiliary_images Native RI translations.
!> \param ao_images Native AO translations.
!> \param center_images Retained original center images.
!> \param covectors Distributed native tensor derivatives.
!> \param coefficient_images Original coupled inverse domain.
!> \param coupled_coefficients Original physical inverse coefficients.
!> \param coefficients_covector Their replicated derivative.
!> \param atom_geometry Positive Cartesian energy derivatives.
!> \param cell_geometry Lattice derivatives at fixed original Cartesian atoms.
!> \param metric Original fitting interaction.
!> \param shifts Native atom folding vectors.
! **************************************************************************************************
   SUBROUTINE native_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, ao_images, &
                                     center_images, covectors, coefficient_images, coupled_coefficients, &
                                     coefficients_covector, atom_geometry, cell_geometry, metric, shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: coefficients_covector(:, :, :)
      REAL(dp), INTENT(OUT)                              :: atom_geometry(:, :), cell_geometry(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN)                                :: shifts(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: factors(:), shared(:, :, :)
      INTEGER                                            :: atom, axis, first, image, last, natom, &
                                                            nsite, physical_image(3), ri_image, &
                                                            site
      INTEGER, ALLOCATABLE                               :: active(:), groups(:, :), selected(:, :)
      INTEGER, ALLOCATABLE, TARGET                       :: site_images(:, :)
      LOGICAL, ALLOCATABLE                               :: masks(:, :), pair_mask(:, :)
      REAL(dp)                                           :: local_cell(3, 3)
      REAL(dp), ALLOCATABLE                              :: local_atoms(:, :), &
                                                            local_auxiliary(:, :), positions(:, :)
      TYPE(gto_basis_set_p_type), ALLOCATABLE            :: bases(:)
      TYPE(lattice_potential_cache_type), TARGET         :: cache

      CALL native_shift_groups(frame, shifts, groups, masks)
      natom = SIZE(shifts, 2)
      nsite = natom*SIZE(auxiliary_images, 2)
      CPASSERT(SIZE(auxiliary_bases) == natom)
      CPASSERT(SIZE(ao_images, 2) == SIZE(covectors))
      ALLOCATE (bases(nsite), positions(3, nsite), factors(nsite), site_images(3, nsite), pair_mask(SIZE(masks, 1), 2), &
                active(SIZE(covectors)), local_atoms(3, natom), local_auxiliary(3, nsite))
      IF (PRESENT(coefficients_covector)) ALLOCATE (shared, MOLD=coupled_coefficients)
      CALL active_lattice_covectors(covectors, active)
      factors = CMPLX(1.0_dp, 0.0_dp, dp)
      IF (PRESENT(coefficients_covector)) coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      atom_geometry = 0.0_dp
      cell_geometry = 0.0_dp
      DO first = 1, SIZE(groups, 2)
         cache = lattice_potential_cache_type()
         cache%natom = natom
         cache%site_images => site_images
         pair_mask(:, 1) = masks(:, first)
         DO ri_image = 1, SIZE(auxiliary_images, 2)
         DO atom = 1, natom
            site = (ri_image - 1)*natom + atom
            bases(site)%gto_basis_set => auxiliary_bases(atom)%gto_basis_set
            site_images(:, site) = auxiliary_images(:, ri_image) + groups(:, first) - shifts(:, atom)
            positions(:, site) = frame%positions(:, atom) + MATMUL(frame%cell, REAL(site_images(:, site), dp))
         END DO
         END DO
         DO last = 1, SIZE(groups, 2)
            pair_mask(:, 2) = masks(:, last)
            DO image = 1, SIZE(covectors)
               IF (active(image) == 0) CYCLE
               physical_image = ao_images(:, image) + groups(:, first) - groups(:, last)
               CALL native_center_images(frame, center_images, coefficient_images, physical_image, selected)
               IF (SIZE(selected, 2) == 0) CYCLE
               CALL qs_upf_inverse_hfx_tensor_adjoint(frame, frame, kinds, augmentation, bases, positions, factors, &
                                   selected, covectors(image), metric=metric, atom_geometry=local_atoms, cell_geometry=local_cell, &
                               auxiliary_geometry=local_auxiliary, ao_image=physical_image, coefficient_images=coefficient_images, &
                                                  coupled_coefficients=coupled_coefficients, coupled_coefficients_covector=shared, &
                                                      shared_potentials=cache, ao_mask=pair_mask, owner_local=.TRUE.)
               IF (PRESENT(coefficients_covector)) coefficients_covector = coefficients_covector + shared
               atom_geometry = atom_geometry + local_atoms
               cell_geometry = cell_geometry + local_cell
               DO site = 1, nsite
                  atom = MODULO(site - 1, natom) + 1
                  atom_geometry(:, atom) = atom_geometry(:, atom) + local_auxiliary(:, site)
                  DO axis = 1, 3
                     cell_geometry(axis, :) = cell_geometry(axis, :) + &
                                              local_auxiliary(axis, site)*REAL(site_images(:, site), dp)
                  END DO
               END DO
            END DO
         END DO
      END DO
      ! The folded groups only change the image and auxiliary-center mapping.
      IF (PRESENT(coefficients_covector)) CALL covectors(1)%pgrid%mp_comm_2d%sum(coefficients_covector)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(atom_geometry)
      CALL covectors(1)%pgrid%mp_comm_2d%sum(cell_geometry)
   END SUBROUTINE native_lattice_adjoint

! **************************************************************************************************
!> \brief Contract complete physical AO image covectors with original transition geometry responses.
!>        The native owner supplies the derivative before restricting Gaussian derivative blocks,
!>        including local RI inverse, bump, density, spin and exchange weights. The same cell/atom
!>        auxiliary ordering and complete center sums as in the forward tensor are retained.
!>        The analytic DIRECT or INVERSE_1C projection response is included. Fitting-metric and
!>        ordinary Gaussian derivatives remain native. Outputs are summed once and replicated
!>        on the supplied tensor communicator, which may be a native RI subgroup.
!>        Fixed-geometry Q integrals and auxiliary fields share one bounded cache across directions.
!> \param frame Original atom-local reconstruction and physical geometry.
!> \param kinds ...
!> \param augmentation ...
!> \param auxiliary_bases Native per-atom RI bases.
!> \param auxiliary_images RI cells in the forward cell/atom ordering.
!> \param ao_images Right AO cells in covector ordering.
!> \param center_images Original reconstruction cells used for the forward tensor.
!> \param covectors Complete native energy derivatives in (RI,AO0,AOR) order.
!> \param atom_gradient Replicated positive Cartesian energy gradients.
!> \param strain_gradient Optional replicated affine-strain gradient, with atoms moving with the cell.
!> \param metric Optional native RI interaction, Coulomb by default.
!> \param native_cell_shifts Native atom-folding vectors for the RI image indices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_gradient(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                                  ao_images, center_images, covectors, atom_gradient, strain_gradient, metric, &
                                                  native_cell_shifts)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      INTEGER, INTENT(IN)                                :: auxiliary_images(:, :), ao_images(:, :), &
                                                            center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      REAL(dp), INTENT(OUT)                              :: atom_gradient(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: strain_gradient(3, 3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: native_cell_shifts(:, :)

      REAL(dp)                                           :: cell_geometry(3, 3)

      CPASSERT(frame%atom_local)
      CALL qs_upf_inverse_hfx_lattice_adjoint(frame, kinds, augmentation, auxiliary_bases, auxiliary_images, &
                                              ao_images, center_images, covectors, atom_geometry=atom_gradient, &
                                              cell_geometry=cell_geometry, metric=metric, native_cell_shifts=native_cell_shifts)
      IF (PRESENT(strain_gradient)) THEN
         strain_gradient = MATMUL(atom_gradient, TRANSPOSE(frame%positions)) + &
                           MATMUL(cell_geometry, TRANSPOSE(frame%cell))
      END IF
   END SUBROUTINE qs_upf_inverse_hfx_lattice_gradient

! **************************************************************************************************
!> \brief Select physical images with a nonzero energy covector on any native tensor owner.
!>        Exact zeros are omitted without introducing another screening threshold.
!> \param covectors ...
!> \param active Replicated selection in the original physical AO image order.
! **************************************************************************************************
   SUBROUTINE active_lattice_covectors(covectors, active)
      TYPE(dbt_type), INTENT(INOUT)                      :: covectors(:)
      INTEGER, INTENT(OUT)                               :: active(:)

      INTEGER                                            :: i, image, j, k, nblks(3), owner
      LOGICAL                                            :: found
      REAL(dp), ALLOCATABLE, TARGET                      :: values(:, :, :)

      CPASSERT(SIZE(active) == SIZE(covectors) .AND. SIZE(active) > 0)
      active = 0
      DO image = 1, SIZE(covectors)
         CALL matching_tensor(covectors(1), covectors(image), match_owners=.FALSE.)
         CALL dbt_get_info(covectors(image), nblks_total=nblks)
         DO i = 1, nblks(1)
         DO j = 1, nblks(2)
         DO k = 1, nblks(3)
            IF (active(image) /= 0) CYCLE
            CALL dbt_get_stored_coordinates(covectors(image), [i, j, k], owner)
            IF (owner /= covectors(image)%pgrid%mp_comm_2d%mepos) CYCLE
            CALL dbt_get_block(covectors(image), [i, j, k], values, found)
            IF (found) THEN
               IF (ANY(values /= 0.0_dp)) active(image) = 1
            END IF
            IF (ALLOCATED(values)) DEALLOCATE (values)
         END DO
         END DO
         END DO
      END DO
      ! Every rank must take the same image branches before collective integral evaluation.
      CALL covectors(1)%pgrid%mp_comm_2d%max(active)
   END SUBROUTINE active_lattice_covectors

! **************************************************************************************************
!> \brief Contract the RI owner's energy covector with a distributed integral response.
!>        For a complex tensor the real energy variation is Re sum(conjg(G)*dC). Both native
!>        real components are paired without an extra factor of two. The owner supplies G with
!>        its occupations, exchange fraction, mesh weights and fitting convention. Explicit
!>        responses of the fitting metric remain the owner's separate contribution.
!>        The tensors must have the same full block partition and ownership. Missing blocks
!>        contribute zero. The returned scalar is summed once on their shared communicator.
!> \param covector_real Real component of the owner's energy derivative with respect to C.
!> \param response_real Real component of the original integral response dC.
!> \param contraction Replicated real energy variation from these tensors.
!> \param covector_imaginary Optional imaginary component, paired with response_imaginary.
!> \param response_imaginary Optional imaginary integral response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_contract(covector_real, response_real, contraction, &
                                          covector_imaginary, response_imaginary)
      TYPE(dbt_type), INTENT(INOUT)                      :: covector_real, response_real
      REAL(dp), INTENT(OUT)                              :: contraction
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: covector_imaginary, response_imaginary

      CPASSERT(PRESENT(covector_imaginary) .EQV. PRESENT(response_imaginary))
      CALL contract_real_tensors(covector_real, response_real, contraction)
      IF (PRESENT(covector_imaginary)) THEN
         BLOCK
            REAL(dp) :: imaginary_contraction

            CALL matching_tensor(covector_real, covector_imaginary)
            CALL contract_real_tensors(covector_imaginary, response_imaginary, imaginary_contraction)
            contraction = contraction + imaginary_contraction
         END BLOCK
      END IF
      CALL covector_real%pgrid%mp_comm_2d%sum(contraction)
   END SUBROUTINE qs_upf_inverse_hfx_contract

! **************************************************************************************************
!> \brief Local Frobenius pairing on native tensor owners, without a collective reduction.
!> \param covector ...
!> \param response ...
!> \param contraction ...
! **************************************************************************************************
   SUBROUTINE contract_real_tensors(covector, response, contraction)
      TYPE(dbt_type), INTENT(INOUT)                      :: covector, response
      REAL(dp), INTENT(OUT)                              :: contraction

      INTEGER                                            :: i, j, k, nblks(3), owner
      LOGICAL                                            :: found_covector, found_response
      REAL(dp), ALLOCATABLE, TARGET                      :: dc(:, :, :), g(:, :, :)

      CALL matching_tensor(covector, response)
      CALL dbt_get_info(covector, nblks_total=nblks)
      contraction = 0.0_dp
      DO i = 1, nblks(1)
      DO j = 1, nblks(2)
      DO k = 1, nblks(3)
         CALL dbt_get_stored_coordinates(covector, [i, j, k], owner)
         IF (owner /= covector%pgrid%mp_comm_2d%mepos) CYCLE
         CALL dbt_get_block(covector, [i, j, k], g, found_covector)
         IF (.NOT. found_covector) CYCLE
         CALL dbt_get_block(response, [i, j, k], dc, found_response)
         IF (found_response) contraction = contraction + SUM(g*dc)
      END DO
      END DO
      END DO
   END SUBROUTINE contract_real_tensors

! **************************************************************************************************
!> \brief Add inverse corrections to the RI owner's full distributed (RI,left AO,right AO) tensors.
!>        The supplied frames must be replicated on the tensor communicator. Their defining
!>        coefficients and responses are prepared collectively before this routine. Integral
!>        evaluation is local to each tensor owner, including blocks absent from the Gaussian
!>        sparsity pattern. The native owner applies its combined filter and fitting metric later.
!>        RI images, factors and reconstruction images are supplied explicitly by that owner.
!>        Supplying ao_image selects individual real-space AO cells 0 and R instead of Bloch
!>        orbitals. This requires a common DIRECT or INVERSE_1C frame. Its hard overlaps are
!>        evaluated for each reconstruction image, before the native local fitting operation.
!>        The complex tensor is represented by two native real tensors with identical ownership.
!>        No exchange fraction, occupation, mesh weight, symmetry factor or RI inverse is applied.
!> \param left_frame ...
!> \param right_frame ...
!> \param kinds Original radial data and native per-kind angular controls.
!> \param augmentation Original Q caches, indexed by native kind. PAW transitions use full AE/PS products.
!> \param auxiliary_bases Native RI bases, one per supplied auxiliary site/image.
!> \param auxiliary_positions Cartesian RI site/image positions, indexed (axis,site).
!> \param auxiliary_factors Owner's complex RI conjugation/phase/normalization factors, by site.
!> \param center_images Prescribed original reconstruction images, indexed (axis,image).
!> \param tensor_real Native full tensor to increment, retaining its block partition.
!> \param tensor_imaginary Matching imaginary part, required for nonzero complex corrections.
!> \param response_real Optional native response tensor to increment.
!> \param response_imaginary Matching imaginary response, if the complex tensor is requested.
!> \param atom_response ...
!> \param cell_response ...
!> \param left_k_response ...
!> \param right_k_response ...
!> \param left_coefficients_response Full response from the defining left frame.
!> \param right_coefficients_response Full response from the defining right frame.
!> \param auxiliary_positions_response Cartesian RI site/image motion.
!> \param auxiliary_factors_response Response of the owner's complex RI factors.
!> \param ao_image Optional integer right AO cell R for individual lattice integrals.
!> \param metric Optional native RI interaction, Coulomb by default.
!> \param auxiliary_images Optional fixed auxiliary Gaussian images, at fixed Gamma.
!> \param coefficient_images Coupled physical translations, required for general INVERSE.
!> \param coupled_coefficients Full projector/AO W_Q in coefficient-image order.
!> \param coupled_response Complete coupled dW_Q, required for a general inverse response.
!> \param shared_potentials Optional wrapper-owned fields for the same geometry, auxiliary sites and interaction.
!> \param ao_mask Optional left/right AO selection for a fixed native coordinate-gauge group.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_tensor(left_frame, right_frame, kinds, augmentation, auxiliary_bases, &
                                        auxiliary_positions, auxiliary_factors, center_images, tensor_real, &
                                        tensor_imaginary, response_real, response_imaginary, atom_response, cell_response, &
                                        left_k_response, right_k_response, left_coefficients_response, &
                                        right_coefficients_response, auxiliary_positions_response, auxiliary_factors_response, &
                                        ao_image, metric, auxiliary_images, &
                                        coefficient_images, coupled_coefficients, coupled_response, shared_potentials, ao_mask)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      REAL(dp), INTENT(IN)                               :: auxiliary_positions(:, :)
      COMPLEX(dp), INTENT(IN)                            :: auxiliary_factors(:)
      INTEGER, INTENT(IN)                                :: center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: tensor_real
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: tensor_imaginary, response_real, &
                                                            response_imaginary
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            left_k_response(3), right_k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL :: left_coefficients_response(:, :), &
         right_coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL :: auxiliary_positions_response(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: auxiliary_factors_response(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: ao_image(3)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: auxiliary_images(:, :), &
                                                            coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: shared_potentials
      LOGICAL, INTENT(IN), OPTIONAL                      :: ao_mask(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: correction(:, :, :), dc(:, :, :), &
                                                            dn(:, :, :), native(:, :, :)
      INTEGER :: auxiliary_image, batch_first, batch_last, batch_size, block_i, block_j, block_k, &
         center, center_first, center_last, first, image, image_first, image_last, inner, iset, &
         kind, last, maxl, moment_key(5), nblks(3), nentries, nimages, ninner, nl, nouter, nr, &
         outer, owner, rule, site, slot, start, STOP
      INTEGER, ALLOCATABLE                               :: auxiliary_start(:), sizes_i(:), &
                                                            sizes_j(:), sizes_k(:), start_i(:), &
                                                            start_j(:), start_k(:)
      INTEGER, TARGET                                    :: field_budget, potential_budget
      LOGICAL                                            :: derivatives
      REAL(dp), ALLOCATABLE                              :: radial_weights(:)
      TYPE(gaussian_coulomb_fields_type)                 :: fields
      TYPE(lattice_moment_cache_type), POINTER           :: linear_cache
      TYPE(lattice_overlap_type), ALLOCATABLE            :: overlaps(:, :)
      TYPE(lattice_potential_cache_type), POINTER        :: lattice_potentials
      TYPE(lattice_potential_cache_type), TARGET         :: local_potentials
      TYPE(transition_augmentation_type), ALLOCATABLE, &
         TARGET                                          :: qcache(:, :, :)
      TYPE(transition_augmentation_type), POINTER        :: qentry
      TYPE(uspp_augmentation_type), ALLOCATABLE, TARGET  :: paw_augmentation(:)
      TYPE(uspp_augmentation_type), POINTER              :: transition_augmentation

      lattice_potentials => local_potentials
      IF (PRESENT(shared_potentials)) THEN
         CPASSERT(PRESENT(ao_image))
         lattice_potentials => shared_potentials
      END IF
      CPASSERT(ALL(SHAPE(auxiliary_positions) == [3, SIZE(auxiliary_bases)]))
      CPASSERT(SIZE(auxiliary_factors) == SIZE(auxiliary_bases))
      CPASSERT(SIZE(center_images, 1) == 3 .AND. SIZE(center_images, 2) > 0)
      CPASSERT(SIZE(augmentation) == SIZE(kinds))
      IF (PRESENT(ao_image)) THEN
         CPASSERT(.NOT. PRESENT(auxiliary_images))
         CPASSERT(left_frame%atom_local .EQV. right_frame%atom_local)
         CALL check_coupled_lattice(left_frame, coefficient_images, coupled_coefficients, coupled_response, &
                                    PRESENT(response_real))
         CPASSERT(left_frame%direct .EQV. right_frame%direct)
         CPASSERT(ALL(left_frame%cell == right_frame%cell))
         CPASSERT(ALL(left_frame%positions == right_frame%positions))
         CPASSERT(ALL(left_frame%periodicity == right_frame%periodicity))
         CPASSERT(ALL(left_frame%ao_first == right_frame%ao_first))
         CPASSERT(ALL(left_frame%ao_last == right_frame%ao_last))
         CPASSERT(ALL(left_frame%center_atoms == right_frame%center_atoms))
         CPASSERT(ALL(left_frame%center_kinds == right_frame%center_kinds))
         CPASSERT(SIZE(left_frame%bases) == SIZE(right_frame%bases))
         DO site = 1, SIZE(left_frame%bases)
            IF (.NOT. (ASSOCIATED(left_frame%bases(site)%gto_basis_set, right_frame%bases(site)%gto_basis_set))) THEN
               CPABORT("Transition bases must refer to the same object")
            END IF
         END DO
         CPASSERT(.NOT. PRESENT(left_k_response) .AND. .NOT. PRESENT(right_k_response))
         IF (.NOT. (.NOT. PRESENT(left_coefficients_response) .AND. .NOT. PRESENT(right_coefficients_response))) THEN
            CPABORT("Coefficient responses require a varying transition")
         END IF
      ELSE
         CPASSERT(.NOT. PRESENT(coefficient_images))
         CPASSERT(.NOT. PRESENT(coupled_coefficients) .AND. .NOT. PRESENT(coupled_response))
      END IF
      CALL prepare_paw_transitions(kinds, left_frame, paw_augmentation)
      CALL tensor_partition(left_frame, right_frame, auxiliary_bases, tensor_real, nblks, sizes_i, sizes_j, sizes_k, &
                            start_i, start_j, start_k, auxiliary_start, maxl)
      IF (PRESENT(ao_mask)) THEN
         CPASSERT(PRESENT(ao_image))
         CPASSERT(ALL(SHAPE(ao_mask) == [SIZE(left_frame%coefficients, 2), 2]))
      END IF
      derivatives = PRESENT(response_real)
      IF (PRESENT(tensor_imaginary)) CALL matching_tensor(tensor_real, tensor_imaginary)
      IF (derivatives) THEN
         CALL matching_tensor(tensor_real, response_real)
         CPASSERT(PRESENT(response_imaginary) .EQV. PRESENT(tensor_imaginary))
         IF (PRESENT(response_imaginary)) CALL matching_tensor(tensor_real, response_imaginary)
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         IF (.NOT. PRESENT(ao_image)) THEN
            CPASSERT(PRESENT(left_k_response) .AND. PRESENT(right_k_response))
            IF (.NOT. (PRESENT(left_coefficients_response) .AND. PRESENT(right_coefficients_response))) THEN
               CPABORT("Both coefficient responses are required")
            END IF
         END IF
         IF (.NOT. (PRESENT(auxiliary_positions_response) .AND. PRESENT(auxiliary_factors_response))) THEN
            CPABORT("Both auxiliary responses are required")
         END IF
         CPASSERT(ALL(SHAPE(auxiliary_positions_response) == SHAPE(auxiliary_positions)))
         CPASSERT(SIZE(auxiliary_factors_response) == SIZE(auxiliary_factors))
      ELSE
         CPASSERT(.NOT. PRESENT(response_imaginary))
      END IF
      CALL init_lebedev_grids()
      CALL gaussian_coulomb_fields_init(maxl)
      nouter = nblks(2)*nblks(3)
      ninner = nblks(1)
      IF (.NOT. PRESENT(ao_image)) THEN
         nouter = nblks(1)
         ninner = nblks(2)*nblks(3)
      END IF
      nimages = SIZE(center_images, 2)
      nentries = SIZE(left_frame%center_atoms)*nimages
      DO outer = 1, nouter
         batch_size = MAX(1, nentries)
         IF (PRESENT(ao_image)) THEN
            block_j = (outer - 1)/nblks(3) + 1
            block_k = MOD(outer - 1, nblks(3)) + 1
            batch_size = lattice_field_batch_size(left_frame, kinds, augmentation, paw_augmentation, &
                                                  sizes_j(block_j), sizes_k(block_k), maxl, nimages, derivatives)
         ELSE
            block_i = outer
            ALLOCATE (qcache(SIZE(left_frame%center_atoms), SIZE(center_images, 2), sizes_i(block_i)))
            potential_budget = max_cached_potential_words
         END IF
         ! Reuse every group's fields across all auxiliary shells before releasing its cache.
         DO batch_first = 1, nentries, batch_size
            batch_last = batch_first + MIN(batch_size, nentries - batch_first + 1) - 1
            center_first = (batch_first - 1)/nimages + 1
            center_last = (batch_last - 1)/nimages + 1
            IF (PRESENT(ao_image)) THEN
               ALLOCATE (overlaps(SIZE(left_frame%center_atoms), nimages))
               field_budget = max_cached_lattice_field_words
            END IF
            DO inner = 1, ninner
               IF (PRESENT(ao_image)) THEN
                  block_i = inner
               ELSE
                  block_j = (inner - 1)/nblks(3) + 1
                  block_k = MOD(inner - 1, nblks(3)) + 1
               END IF
               CALL dbt_get_stored_coordinates(tensor_real, [block_i, block_j, block_k], owner)
               IF (owner /= tensor_real%pgrid%mp_comm_2d%mepos) CYCLE
               IF (PRESENT(ao_mask)) THEN
                  IF (.NOT. ANY(ao_mask(start_j(block_j):start_j(block_j + 1) - 1, 1))) CYCLE
                  IF (.NOT. ANY(ao_mask(start_k(block_k):start_k(block_k + 1) - 1, 2))) CYCLE
               END IF
               nl = sizes_j(block_j)
               nr = sizes_k(block_k)
               ALLOCATE (native(sizes_i(block_i), nl, nr), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
               IF (derivatives) ALLOCATE (dn(sizes_i(block_i), nl, nr), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
               DO site = 1, SIZE(auxiliary_bases)
                  IF (auxiliary_start(site + 1) <= start_i(block_i) .OR. &
                      auxiliary_start(site) >= start_i(block_i + 1)) CYCLE
                  first = auxiliary_start(site)
                  DO iset = 1, auxiliary_bases(site)%gto_basis_set%nset
                     last = first + auxiliary_bases(site)%gto_basis_set%nsgf_set(iset) - 1
                     start = MAX(first, start_i(block_i))
                     STOP = MIN(last, start_i(block_i + 1) - 1)
                     IF (start <= STOP) THEN
                        CALL prepare_auxiliary_fields(auxiliary_bases(site)%gto_basis_set, iset, fields, metric)
                        ALLOCATE (correction(nl, nr, fields%nfunction))
                        IF (derivatives) ALLOCATE (dc(nl, nr, fields%nfunction))
                        DO center = center_first, center_last
                           kind = left_frame%center_kinds(center)
                           CPASSERT(ASSOCIATED(kinds(kind)%sgp_potential))
                           CPASSERT(ALLOCATED(kinds(kind)%sgp_potential%upf_data))
                           transition_augmentation => augmentation(kind)
                           IF (paw_augmentation(kind)%nproj > 0) transition_augmentation => paw_augmentation(kind)
                           ! NC centers have neither reconstruction differences nor transition augmentation.
                           IF (transition_augmentation%nproj == 0 .AND. &
                               left_frame%delta_cache(kind)%radius == 0.0_dp .AND. &
                               right_frame%delta_cache(kind)%radius == 0.0_dp) CYCLE
                           ASSOCIATE (pot => kinds(kind)%sgp_potential%upf_data)
                              ALLOCATE (radial_weights(SIZE(pot%r)))
                              radial_weights(:) = upf_radial_weights(pot)*pot%r**2
                              rule = MAX(get_number_of_lebedev_grid(n=kinds(kind)%ngrid_ang), &
                                         get_number_of_lebedev_grid(l=MAX(0, transition_augmentation%lmax) + maxl + 1))
                              image_first = 1
                              image_last = nimages
                              IF (center == center_first) image_first = MOD(batch_first - 1, nimages) + 1
                              IF (center == center_last) image_last = MOD(batch_last - 1, nimages) + 1
                              DO image = image_first, image_last
                                 IF (ALLOCATED(overlaps)) overlaps(center, image)%field_budget => field_budget
                                 NULLIFY (qentry)
                                 IF (ALLOCATED(qcache)) THEN
                                    slot = start - start_i(block_i) + 1
                                    qentry => qcache(center, image, slot)
                                    qentry%potential_budget => potential_budget
                                 ELSE IF (PRESENT(ao_image)) THEN
                                   CALL lattice_potential_entry(lattice_potentials, [center, center_images(:, image), site, iset], &
                                                                 transition_augmentation%nproj, fields%nfunction, &
                                                                 derivatives, qentry)
                                 END IF
                                 NULLIFY (linear_cache)
                                 moment_key = 0
                                 IF (.NOT. derivatives .AND. PRESENT(ao_image)) THEN
                                    IF (ASSOCIATED(lattice_potentials%site_images)) THEN
                                       CPASSERT(lattice_potentials%natom > 0)
                                       linear_cache => lattice_potentials%moments
                                       moment_key = [MODULO(site - 1, lattice_potentials%natom) + 1, &
                                                     lattice_potentials%site_images(:, site) - center_images(:, image), iset]
                                    ELSE IF (ASSOCIATED(lattice_potentials%auxiliary_images)) THEN
                                       CPASSERT(lattice_potentials%natom > 0)
                                       auxiliary_image = (site - 1)/lattice_potentials%natom + 1
                                       linear_cache => lattice_potentials%moments
                                       moment_key = [MODULO(site - 1, lattice_potentials%natom) + 1, &
                                                lattice_potentials%auxiliary_images(:, auxiliary_image) - center_images(:, image), &
                                                     iset]
                                    END IF
                                 END IF
                                 IF (derivatives) THEN
                                    IF (PRESENT(ao_image)) THEN
                                       CALL lattice_center_with_overlaps(left_frame, center, &
                                                                         [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                         [start_k(block_k), start_k(block_k + 1) - 1], &
                                                                         ao_image, center_images(:, image), fields, &
                                                                         auxiliary_positions(:, site), transition_augmentation, &
                                                                         pot%r, radial_weights, lebedev_grid(rule)%r, &
                                                                         fourpi*lebedev_grid(rule)%w, correction, dc, &
                                                                         atom_response, cell_response, &
                                                                         auxiliary_positions_response(:, site), &
                                                                         overlaps=overlaps(center, image), &
                                                                         augmentation_integrals=qentry, &
                                                                         coefficient_images=coefficient_images, &
                                                                         coupled_coefficients=coupled_coefficients, &
                                                                         coupled_response=coupled_response, &
                                                                         difference_cache=lattice_potentials)
                                    ELSE
                                       CALL qs_upf_inverse_hfx_center(left_frame, right_frame, center, &
                                                                      [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                      [start_k(block_k), start_k(block_k + 1) - 1], fields, &
                                                                      auxiliary_positions(:, site), transition_augmentation, &
                                                                      pot%r, radial_weights, lebedev_grid(rule)%r, &
                                                                      fourpi*lebedev_grid(rule)%w, correction, dc, &
                                                                  atom_response, cell_response, left_k_response, right_k_response, &
                                                                      left_coefficients_response, right_coefficients_response, &
                                                                   auxiliary_positions_response(:, site), center_images(:, image), &
                                                                      auxiliary_images, qentry)
                                    END IF
                                 ELSE
                                    IF (PRESENT(ao_image)) THEN
                                       CALL lattice_center_with_overlaps(left_frame, center, &
                                                                         [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                         [start_k(block_k), start_k(block_k + 1) - 1], &
                                                                         ao_image, center_images(:, image), fields, &
                                                                         auxiliary_positions(:, site), transition_augmentation, &
                                                                         pot%r, radial_weights, lebedev_grid(rule)%r, &
                                                                         fourpi*lebedev_grid(rule)%w, correction, &
                                                                         overlaps=overlaps(center, image), &
                                                                         augmentation_integrals=qentry, &
                                                                         coefficient_images=coefficient_images, &
                                                                         coupled_coefficients=coupled_coefficients, &
                                                                         coupled_response=coupled_response, &
                                                                         moment_cache=linear_cache, moment_key=moment_key, &
                                                                         difference_cache=lattice_potentials)
                                    ELSE
                                       CALL qs_upf_inverse_hfx_center(left_frame, right_frame, center, &
                                                                      [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                      [start_k(block_k), start_k(block_k + 1) - 1], fields, &
                                                                      auxiliary_positions(:, site), transition_augmentation, &
                                                                      pot%r, radial_weights, lebedev_grid(rule)%r, &
                                                                      fourpi*lebedev_grid(rule)%w, correction, &
                                                                      image_shift=center_images(:, image), &
                                                                   auxiliary_images=auxiliary_images, augmentation_integrals=qentry)
                                    END IF
                                 END IF
                                 native(start - start_i(block_i) + 1:STOP - start_i(block_i) + 1, :, :) = &
                                    native(start - start_i(block_i) + 1:STOP - start_i(block_i) + 1, :, :) + &
                                    auxiliary_factors(site)*RESHAPE(correction(:, :, start - first + 1:STOP - first + 1), &
                                                                    [STOP - start + 1, nl, nr], ORDER=[2, 3, 1])
                                 IF (derivatives) THEN
                                    dn(start - start_i(block_i) + 1:STOP - start_i(block_i) + 1, :, :) = &
                                       dn(start - start_i(block_i) + 1:STOP - start_i(block_i) + 1, :, :) + &
                                       RESHAPE(auxiliary_factors(site)*dc(:, :, start - first + 1:STOP - first + 1) + &
                                            auxiliary_factors_response(site)*correction(:, :, start - first + 1:STOP - first + 1), &
                                               [STOP - start + 1, nl, nr], ORDER=[2, 3, 1])
                                 END IF
                              END DO
                              DEALLOCATE (radial_weights)
                           END ASSOCIATE
                        END DO
                        DEALLOCATE (correction)
                        IF (derivatives) DEALLOCATE (dc)
                     END IF
                     first = last + 1
                  END DO
               END DO
               IF (PRESENT(ao_mask)) THEN
                  WHERE (.NOT. SPREAD(SPREAD(ao_mask(start_j(block_j):start_j(block_j + 1) - 1, 1), 2, nr) .AND. &
                                      SPREAD(ao_mask(start_k(block_k):start_k(block_k + 1) - 1, 2), 1, nl), 1, sizes_i(block_i)))
                     native = CMPLX(0.0_dp, 0.0_dp, dp)
                  END WHERE
                  IF (derivatives) THEN
                     WHERE (.NOT. SPREAD(SPREAD(ao_mask(start_j(block_j):start_j(block_j + 1) - 1, 1), 2, nr) .AND. &
                                         SPREAD(ao_mask(start_k(block_k):start_k(block_k + 1) - 1, 2), 1, nl), 1, sizes_i(block_i)))
                        dn = CMPLX(0.0_dp, 0.0_dp, dp)
                     END WHERE
                  END IF
               END IF
               CALL dbt_put_block(tensor_real, [block_i, block_j, block_k], SHAPE(native), REAL(native, dp), summation=.TRUE.)
               IF (PRESENT(tensor_imaginary)) THEN
                  CALL dbt_put_block(tensor_imaginary, [block_i, block_j, block_k], SHAPE(native), AIMAG(native), summation=.TRUE.)
               ELSE
                  CPASSERT(ALL(AIMAG(native) == 0.0_dp))
               END IF
               IF (derivatives) THEN
                  CALL dbt_put_block(response_real, [block_i, block_j, block_k], SHAPE(dn), REAL(dn, dp), summation=.TRUE.)
                  IF (PRESENT(response_imaginary)) THEN
                     CALL dbt_put_block(response_imaginary, [block_i, block_j, block_k], SHAPE(dn), AIMAG(dn), summation=.TRUE.)
                  ELSE
                     CPASSERT(ALL(AIMAG(dn) == 0.0_dp))
                  END IF
                  DEALLOCATE (dn)
               END IF
               DEALLOCATE (native)
            END DO
            IF (ALLOCATED(overlaps)) DEALLOCATE (overlaps)
         END DO
         IF (ALLOCATED(qcache)) DEALLOCATE (qcache)
      END DO
      CALL dbt_finalize(tensor_real)
      IF (PRESENT(tensor_imaginary)) CALL dbt_finalize(tensor_imaginary)
      IF (derivatives) CALL dbt_finalize(response_real)
      IF (PRESENT(response_imaginary)) CALL dbt_finalize(response_imaginary)
   END SUBROUTINE qs_upf_inverse_hfx_tensor

! **************************************************************************************************
!> \brief Bound center/image groups so their orbital fields can be reused within the cache limit.
!>        A single center whose fields exceed that limit retains the uncached evaluation.
!> \param frame Original orbital reconstruction.
!> \param kinds Original radial datasets and atomic quadratures.
!> \param augmentation Original ultrasoft transition fields.
!> \param paw_augmentation Original PAW valence transition fields.
!> \param nl Number of left orbital functions in the block.
!> \param nr Number of right orbital functions in the block.
!> \param maxl Maximum auxiliary angular momentum.
!> \param nimages Number of reconstruction images.
!> \param derivatives Whether the matching geometry-response fields are cached.
!> \return Number of center/image entries per group, at least one.
! **************************************************************************************************
   FUNCTION lattice_field_batch_size(frame, kinds, augmentation, paw_augmentation, nl, nr, maxl, nimages, &
                                     derivatives) RESULT(batch_size)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation(:), paw_augmentation(:)
      INTEGER, INTENT(IN)                                :: nl, nr, maxl, nimages
      LOGICAL, INTENT(IN)                                :: derivatives
      INTEGER                                            :: batch_size

      INTEGER                                            :: center, kind, lmax, nproj, nrows, rule
      INTEGER(int_8)                                     :: largest, words

      batch_size = MAX(1, SIZE(frame%center_atoms)*nimages)
      IF (frame%direct) RETURN
      largest = 0_int_8
      DO center = 1, SIZE(frame%center_atoms)
         kind = frame%center_kinds(center)
         CPASSERT(ASSOCIATED(kinds(kind)%sgp_potential))
         CPASSERT(ALLOCATED(kinds(kind)%sgp_potential%upf_data))
         lmax = augmentation(kind)%lmax
         IF (paw_augmentation(kind)%nproj > 0) lmax = paw_augmentation(kind)%lmax
         rule = MAX(get_number_of_lebedev_grid(n=kinds(kind)%ngrid_ang), &
                    get_number_of_lebedev_grid(l=MAX(0, lmax) + maxl + 1))
         ASSOCIATE (pot => kinds(kind)%sgp_potential%upf_data)
            nrows = COUNT(pot%r < frame%delta_cache(kind)%radius .AND. upf_radial_weights(pot)*pot%r**2 /= 0.0_dp)
         END ASSOCIATE
         words = 4_int_8*INT(SIZE(lebedev_grid(rule)%w), int_8)*(INT(nl, int_8) + INT(nr, int_8))*INT(nrows, int_8)
         IF (derivatives) words = 2_int_8*words
         nproj = frame%projector_last(center) - frame%projector_first(center) + 1
         words = words + 4_int_8*INT(SIZE(lebedev_grid(rule)%w), int_8)*INT(nproj, int_8)*INT(nrows, int_8)
         largest = MAX(largest, words)
      END DO
      IF (largest > 0_int_8) THEN
         batch_size = MAX(1, INT(MIN(INT(batch_size, int_8), INT(max_cached_lattice_field_words, int_8)/largest)))
      END IF
   END FUNCTION lattice_field_batch_size

! **************************************************************************************************
!> \brief Return coefficient and geometry covectors from the native RI owner's energy derivative.
!>        Only stored covector blocks contribute. Both complex components retain their original
!>        ownership and AO/RI ordering. The conjugate auxiliary image factor returns the local
!>        integral covector. Local center/image covectors are summed once on the tensor communicator.
!>        Every rank participates, including ranks without blocks. Frames and output coefficients
!>        are replicated on that communicator. Coupled coefficients then enter the defining inverse solve.
!>        Local hard-projector overlap covectors instead contract directly into analytic geometry.
!>        The optional geometry contraction holds W fixed. The caller adds the defining-projection
!>        response from the returned coefficient covectors. It can reuse that inverse adjoint for
!>        different directions. Explicit auxiliary image-factor responses are included even when
!>        the factor itself is zero. The native fitting-metric derivative remains separate.
!>        Omit coefficient outputs when reusing their adjoint for additional geometry directions.
!> \param left_frame ...
!> \param right_frame ...
!> \param kinds ...
!> \param augmentation ...
!> \param auxiliary_bases ...
!> \param auxiliary_positions ...
!> \param auxiliary_factors ...
!> \param center_images ...
!> \param covector_real Native real energy derivative, ordered (RI,left AO,right AO).
!> \param left_coefficients_covector Optional full replicated derivative with respect to the left W.
!> \param right_coefficients_covector Optional full replicated derivative with respect to the right W.
!> \param covector_imaginary Optional matching imaginary energy derivative, otherwise zero.
!> \param geometry_response Optional replicated explicit geometry/Bloch derivative at fixed W.
!> \param atom_response Cartesian motion of every native atom and Gaussian center.
!> \param cell_response Cartesian lattice response.
!> \param left_k_response Left reduced Bloch-vector response.
!> \param right_k_response Right reduced Bloch-vector response.
!> \param auxiliary_positions_response Motion of every supplied RI site/image.
!> \param auxiliary_factors_response Response of the owner's complex RI image factors.
!> \param metric Optional native RI interaction, Coulomb by default.
!> \param auxiliary_images Optional fixed auxiliary Gaussian images, at fixed Gamma.
!> \param atom_geometry Full native-center derivative, holding supplied coupled W, k and auxiliary factors fixed.
!> \param cell_geometry Optional full lattice derivative at fixed native and auxiliary centers.
!> \param auxiliary_geometry Optional full derivative for each independent auxiliary center.
!> \param ao_image Optional physical right AO translation, without reciprocal phases.
!> \param coefficient_images Coupled physical translations, absent for atom-local geometry.
!> \param coupled_coefficients Full projector/AO W_Q in coefficient-image order.
!> \param coupled_coefficients_covector Optional full replicated derivative of the shared W_Q.
!> \param shared_potentials Optional wrapper-owned fields for the same geometry, auxiliary sites and interaction.
!> \param ao_mask Left and right AO columns in the fixed coordinate-gauge group.
!> \param owner_local Return unreduced contributions for a physical lattice geometry batch.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_tensor_adjoint(left_frame, right_frame, kinds, augmentation, auxiliary_bases, &
                                                auxiliary_positions, auxiliary_factors, center_images, covector_real, &
                                                left_coefficients_covector, right_coefficients_covector, covector_imaginary, &
                                                geometry_response, atom_response, cell_response, left_k_response, &
                                                right_k_response, auxiliary_positions_response, auxiliary_factors_response, &
                                                metric, auxiliary_images, atom_geometry, cell_geometry, auxiliary_geometry, &
                                                ao_image, coefficient_images, coupled_coefficients, coupled_coefficients_covector, &
                                                shared_potentials, ao_mask, owner_local)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(uspp_augmentation_type), INTENT(IN), TARGET   :: augmentation(:)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      REAL(dp), INTENT(IN)                               :: auxiliary_positions(:, :)
      COMPLEX(dp), INTENT(IN)                            :: auxiliary_factors(:)
      INTEGER, INTENT(IN)                                :: center_images(:, :)
      TYPE(dbt_type), INTENT(INOUT)                      :: covector_real
      COMPLEX(dp), INTENT(OUT), OPTIONAL :: left_coefficients_covector(:, :), &
         right_coefficients_covector(:, :)
      TYPE(dbt_type), INTENT(INOUT), OPTIONAL            :: covector_imaginary
      REAL(dp), INTENT(OUT), OPTIONAL                    :: geometry_response
      REAL(dp), INTENT(IN), OPTIONAL :: atom_response(:, :), cell_response(3, 3), &
         left_k_response(3), right_k_response(3), auxiliary_positions_response(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: auxiliary_factors_response(:)
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric
      INTEGER, INTENT(IN), OPTIONAL                      :: auxiliary_images(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3), &
                                                            auxiliary_geometry(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: ao_image(3), coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL :: coupled_coefficients_covector(:, :, :)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: shared_potentials
      LOGICAL, INTENT(IN), OPTIONAL                      :: ao_mask(:, :), owner_local

      COMPLEX(dp), ALLOCATABLE :: correction(:, :, :), dc(:, :, :), factor_covector(:, :, :), &
         g(:, :, :), gl(:, :), gl_lattice(:, :, :), gr(:, :), gr_lattice(:, :, :), local(:, :, :), &
         zero_coupled(:, :, :), zero_left(:, :), zero_right(:, :)
      INTEGER :: batch_first, batch_last, batch_size, block_i, block_j, block_k, center, &
         center_first, center_last, finish, first, image, image_first, image_last, inner, iset, &
         kind, last, maxl, nblks(3), nentries, nimages, ninner, nl, nouter, nr, outer, owner, &
         rule, site, slot, start
      INTEGER, ALLOCATABLE                               :: auxiliary_start(:), sizes_i(:), &
                                                            sizes_j(:), sizes_k(:), start_i(:), &
                                                            start_j(:), start_k(:)
      INTEGER, TARGET                                    :: field_budget, potential_budget
      LOGICAL                                            :: coefficients, derivatives, field_cache, &
                                                            found_imaginary, found_real, &
                                                            full_geometry, physical
      REAL(dp)                                           :: local_auxiliary(3), local_cell(3, 3)
      REAL(dp), ALLOCATABLE                              :: local_atoms(:, :), radial_weights(:)
      REAL(dp), ALLOCATABLE, TARGET                      :: imaginary_block(:, :, :), &
                                                            real_block(:, :, :)
      TYPE(gaussian_coulomb_fields_type)                 :: fields
      TYPE(lattice_overlap_type), ALLOCATABLE, TARGET    :: overlaps(:, :)
      TYPE(lattice_overlap_type), POINTER                :: field_entry
      TYPE(lattice_potential_cache_type), POINTER        :: lattice_potentials
      TYPE(lattice_potential_cache_type), TARGET         :: local_potentials
      TYPE(transition_augmentation_type), ALLOCATABLE, &
         TARGET                                          :: qcache(:, :, :)
      TYPE(transition_augmentation_type), POINTER        :: qentry
      TYPE(uspp_augmentation_type), ALLOCATABLE, TARGET  :: paw_augmentation(:)
      TYPE(uspp_augmentation_type), POINTER              :: transition_augmentation

      lattice_potentials => local_potentials
      IF (PRESENT(shared_potentials)) THEN
         CPASSERT(PRESENT(ao_image))
         lattice_potentials => shared_potentials
      END IF
      CPASSERT(ALL(SHAPE(auxiliary_positions) == [3, SIZE(auxiliary_bases)]))
      CPASSERT(SIZE(auxiliary_factors) == SIZE(auxiliary_bases))
      CPASSERT(SIZE(center_images, 1) == 3 .AND. SIZE(center_images, 2) > 0)
      CPASSERT(SIZE(augmentation) == SIZE(kinds))
      physical = PRESENT(ao_image)
      IF (physical) THEN
         CALL check_coupled_lattice(left_frame, coefficient_images, coupled_coefficients, derivatives=.FALSE.)
         CPASSERT(left_frame%atom_local .EQV. right_frame%atom_local)
         IF (left_frame%atom_local) THEN
            CPASSERT(.NOT. PRESENT(geometry_response))
         END IF
         CPASSERT(ALL(ao_image*left_frame%periodicity == ao_image))
         CPASSERT(.NOT. PRESENT(auxiliary_images))
         IF (PRESENT(left_coefficients_covector) .OR. PRESENT(right_coefficients_covector)) THEN
            CPABORT("Physical lattice coefficients require the shared coefficient covector")
         END IF
         CPASSERT(.NOT. PRESENT(left_k_response) .AND. .NOT. PRESENT(right_k_response))
         CPASSERT(ALL(left_frame%cell == right_frame%cell))
         CPASSERT(ALL(left_frame%positions == right_frame%positions))
         CPASSERT(ALL(left_frame%periodicity == right_frame%periodicity))
         CPASSERT(ALL(left_frame%ao_first == right_frame%ao_first))
         CPASSERT(ALL(left_frame%ao_last == right_frame%ao_last))
         CPASSERT(ALL(left_frame%center_atoms == right_frame%center_atoms))
         CPASSERT(ALL(left_frame%center_kinds == right_frame%center_kinds))
         CPASSERT(SIZE(left_frame%bases) == SIZE(right_frame%bases))
         DO site = 1, SIZE(left_frame%bases)
            IF (.NOT. ASSOCIATED(left_frame%bases(site)%gto_basis_set, right_frame%bases(site)%gto_basis_set)) THEN
               CPABORT("Transition bases must refer to the same object")
            END IF
         END DO
         IF (PRESENT(coupled_coefficients_covector)) THEN
            CPASSERT(.NOT. left_frame%atom_local)
            IF (ANY(SHAPE(coupled_coefficients_covector) /= SHAPE(coupled_coefficients))) THEN
               CPABORT("Invalid coupled coefficient covector dimensions")
            END IF
            coupled_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
      ELSE
         CPASSERT(.NOT. PRESENT(coefficient_images))
         IF (PRESENT(coupled_coefficients) .OR. PRESENT(coupled_coefficients_covector)) THEN
            CPABORT("Coupled coefficients require a physical AO image")
         END IF
      END IF
      CALL prepare_paw_transitions(kinds, left_frame, paw_augmentation)
      IF (PRESENT(left_coefficients_covector)) THEN
         CPASSERT(ALL(SHAPE(left_coefficients_covector) == SHAPE(left_frame%coefficients)))
         left_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (PRESENT(right_coefficients_covector)) THEN
         IF (ANY(SHAPE(right_coefficients_covector) /= SHAPE(right_frame%coefficients))) THEN
            CPABORT("Invalid right coefficient covector dimensions")
         END IF
         right_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      CALL tensor_partition(left_frame, right_frame, auxiliary_bases, covector_real, nblks, sizes_i, sizes_j, sizes_k, &
                            start_i, start_j, start_k, auxiliary_start, maxl)
      IF (PRESENT(ao_mask)) THEN
         CPASSERT(physical)
         CPASSERT(ALL(SHAPE(ao_mask) == [SIZE(left_frame%coefficients, 2), 2]))
      END IF
      IF (PRESENT(covector_imaginary)) CALL matching_tensor(covector_real, covector_imaginary)
      coefficients = PRESENT(left_coefficients_covector) .OR. PRESENT(right_coefficients_covector) .OR. &
                     PRESENT(coupled_coefficients_covector)
      derivatives = PRESENT(geometry_response)
      full_geometry = PRESENT(atom_geometry) .OR. PRESENT(cell_geometry) .OR. PRESENT(auxiliary_geometry)
      CPASSERT(coefficients .OR. derivatives .OR. full_geometry)
      IF (full_geometry) THEN
         IF (.NOT. (PRESENT(atom_geometry) .AND. PRESENT(cell_geometry) .AND. PRESENT(auxiliary_geometry))) THEN
            CPABORT("All explicit geometry outputs are required")
         END IF
         IF (.NOT. ALL(SHAPE(atom_geometry) == SHAPE(left_frame%positions))) THEN
            CPABORT("Invalid atomic geometry dimensions")
         END IF
         IF (.NOT. ALL(SHAPE(auxiliary_geometry) == SHAPE(auxiliary_positions))) THEN
            CPABORT("Invalid auxiliary geometry dimensions")
         END IF
         atom_geometry = 0.0_dp
         cell_geometry = 0.0_dp
         auxiliary_geometry = 0.0_dp
         ALLOCATE (local_atoms(3, SIZE(left_frame%positions, 2)))
      END IF
      IF (derivatives) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         IF (.NOT. physical) THEN
            CPASSERT(PRESENT(left_k_response) .AND. PRESENT(right_k_response))
         END IF
         IF (.NOT. (PRESENT(auxiliary_positions_response) .AND. PRESENT(auxiliary_factors_response))) THEN
            CPABORT("Both auxiliary responses are required")
         END IF
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(left_frame%positions)))
         CPASSERT(ALL(SHAPE(auxiliary_positions_response) == SHAPE(auxiliary_positions)))
         CPASSERT(SIZE(auxiliary_factors_response) == SIZE(auxiliary_factors))
         ALLOCATE (zero_left, MOLD=left_frame%coefficients)
         ALLOCATE (zero_right, MOLD=right_frame%coefficients)
         zero_left = CMPLX(0.0_dp, 0.0_dp, dp)
         zero_right = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (physical) THEN
            ALLOCATE (zero_coupled(SIZE(coupled_coefficients, 1), SIZE(coupled_coefficients, 2), &
                                   SIZE(coupled_coefficients, 3)), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
         END IF
         geometry_response = 0.0_dp
      END IF
      CALL init_lebedev_grids()
      CALL gaussian_coulomb_fields_init(maxl)
      ! Geometry fields depend on the AO pair and reconstruction image, not the RI shell.
      ! Bound their lifetime and payload while retaining the original uncached evaluation.
      field_cache = physical .AND. full_geometry .AND. .NOT. left_frame%direct
      nimages = SIZE(center_images, 2)
      nentries = SIZE(left_frame%center_atoms)*nimages
      nouter = nblks(1)
      ninner = nblks(2)*nblks(3)
      IF (field_cache) THEN
         nouter = nblks(2)*nblks(3)
         ninner = nblks(1)
      END IF
      DO outer = 1, nouter
         IF (field_cache) THEN
            block_j = (outer - 1)/nblks(3) + 1
            block_k = MOD(outer - 1, nblks(3)) + 1
            batch_size = lattice_field_batch_size(left_frame, kinds, augmentation, paw_augmentation, &
                                                  sizes_j(block_j), sizes_k(block_k), maxl, nimages, .TRUE.)
         ELSE
            block_i = outer
            batch_size = MAX(1, nentries)
            IF (.NOT. physical) THEN
               ALLOCATE (qcache(SIZE(left_frame%center_atoms), nimages, sizes_i(block_i)))
               potential_budget = max_cached_potential_words
            END IF
         END IF
         DO batch_first = 1, nentries, batch_size
            batch_last = batch_first + MIN(batch_size, nentries - batch_first + 1) - 1
            center_first = (batch_first - 1)/nimages + 1
            center_last = (batch_last - 1)/nimages + 1
            IF (field_cache) THEN
               ALLOCATE (overlaps(SIZE(left_frame%center_atoms), nimages))
               field_budget = max_cached_lattice_field_words
            END IF
            DO inner = 1, ninner
               IF (field_cache) THEN
                  block_i = inner
               ELSE
                  block_j = (inner - 1)/nblks(3) + 1
                  block_k = MOD(inner - 1, nblks(3)) + 1
               END IF
               CALL dbt_get_stored_coordinates(covector_real, [block_i, block_j, block_k], owner)
               IF (owner /= covector_real%pgrid%mp_comm_2d%mepos) CYCLE
               CALL dbt_get_block(covector_real, [block_i, block_j, block_k], real_block, found_real)
               found_imaginary = .FALSE.
               IF (PRESENT(covector_imaginary)) THEN
                  CALL dbt_get_block(covector_imaginary, [block_i, block_j, block_k], imaginary_block, found_imaginary)
               END IF
               IF (.NOT. (found_real .OR. found_imaginary)) CYCLE
               nl = sizes_j(block_j)
               nr = sizes_k(block_k)
               ALLOCATE (g(sizes_i(block_i), nl, nr), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
               IF (found_real) g(:, :, :) = CMPLX(real_block, 0.0_dp, dp)
               IF (found_imaginary) g(:, :, :) = g + CMPLX(0.0_dp, imaginary_block, dp)
               IF (PRESENT(ao_mask)) THEN
                  WHERE (.NOT. SPREAD(SPREAD(ao_mask(start_j(block_j):start_j(block_j + 1) - 1, 1), 2, nr) .AND. &
                                      SPREAD(ao_mask(start_k(block_k):start_k(block_k + 1) - 1, 2), 1, nl), 1, sizes_i(block_i)))
                     g = CMPLX(0.0_dp, 0.0_dp, dp)
                  END WHERE
                  IF (ALL(g == CMPLX(0.0_dp, 0.0_dp, dp))) THEN
                     DEALLOCATE (g)
                     CYCLE
                  END IF
               END IF
               IF (physical .AND. .NOT. left_frame%atom_local .AND. (coefficients .OR. full_geometry)) THEN
                  ALLOCATE (gl_lattice(SIZE(coupled_coefficients, 1), nl, SIZE(coefficient_images, 2)), &
                            gr_lattice(SIZE(coupled_coefficients, 1), nr, SIZE(coefficient_images, 2)))
               ELSE IF (.NOT. physical .AND. (coefficients .OR. full_geometry)) THEN
                  ALLOCATE (gl(SIZE(left_frame%coefficients, 1), nl), gr(SIZE(right_frame%coefficients, 1), nr))
               END IF
               DO site = 1, SIZE(auxiliary_bases)
                  IF (auxiliary_start(site + 1) <= start_i(block_i) .OR. &
                      auxiliary_start(site) >= start_i(block_i + 1)) CYCLE
                  first = auxiliary_start(site)
                  DO iset = 1, auxiliary_bases(site)%gto_basis_set%nset
                     last = first + auxiliary_bases(site)%gto_basis_set%nsgf_set(iset) - 1
                     start = MAX(first, start_i(block_i))
                     finish = MIN(last, start_i(block_i + 1) - 1)
                     IF (start <= finish) THEN
                        ! An absent RI covector slice contributes no value or geometry derivative.
                        IF (ALL(g(start - start_i(block_i) + 1:finish - start_i(block_i) + 1, :, :) == &
                                CMPLX(0.0_dp, 0.0_dp, dp))) THEN
                           first = last + 1
                           CYCLE
                        END IF
                        CALL prepare_auxiliary_fields(auxiliary_bases(site)%gto_basis_set, iset, fields, metric)
                        ALLOCATE (local(nl, nr, fields%nfunction), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
                        local(:, :, start - first + 1:finish - first + 1) = CONJG(auxiliary_factors(site))* &
                                                      RESHAPE(g(start - start_i(block_i) + 1:finish - start_i(block_i) + 1, :, :), &
                                                                                    [nl, nr, finish - start + 1], ORDER=[3, 1, 2])
                        IF (derivatives) THEN
                           ALLOCATE (factor_covector(nl, nr, fields%nfunction), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
                           ALLOCATE (correction(nl, nr, fields%nfunction), dc(nl, nr, fields%nfunction))
                           factor_covector(:, :, start - first + 1:finish - first + 1) = CONJG(auxiliary_factors_response(site))* &
                                                      RESHAPE(g(start - start_i(block_i) + 1:finish - start_i(block_i) + 1, :, :), &
                                                                                      [nl, nr, finish - start + 1], ORDER=[3, 1, 2])
                        END IF
                        DO center = center_first, center_last
                           kind = left_frame%center_kinds(center)
                           CPASSERT(ASSOCIATED(kinds(kind)%sgp_potential))
                           CPASSERT(ALLOCATED(kinds(kind)%sgp_potential%upf_data))
                           transition_augmentation => augmentation(kind)
                           IF (paw_augmentation(kind)%nproj > 0) transition_augmentation => paw_augmentation(kind)
                           IF (transition_augmentation%nproj == 0 .AND. &
                               left_frame%delta_cache(kind)%radius == 0.0_dp .AND. &
                               right_frame%delta_cache(kind)%radius == 0.0_dp) CYCLE
                           ASSOCIATE (pot => kinds(kind)%sgp_potential%upf_data)
                              ALLOCATE (radial_weights(SIZE(pot%r)))
                              radial_weights(:) = upf_radial_weights(pot)*pot%r**2
                              rule = MAX(get_number_of_lebedev_grid(n=kinds(kind)%ngrid_ang), &
                                         get_number_of_lebedev_grid(l=MAX(0, transition_augmentation%lmax) + maxl + 1))
                              image_first = 1
                              image_last = nimages
                              IF (center == center_first) image_first = MOD(batch_first - 1, nimages) + 1
                              IF (center == center_last) image_last = MOD(batch_last - 1, nimages) + 1
                              DO image = image_first, image_last
                                 NULLIFY (field_entry)
                                 IF (ALLOCATED(overlaps)) THEN
                                    field_entry => overlaps(center, image)
                                    field_entry%field_budget => field_budget
                                 END IF
                                 NULLIFY (qentry)
                                 IF (physical) THEN
                                   CALL lattice_potential_entry(lattice_potentials, [center, center_images(:, image), site, iset], &
                                                                 transition_augmentation%nproj, fields%nfunction, &
                                                                 full_geometry, qentry)
                                 ELSE
                                    slot = start - start_i(block_i) + 1
                                    qcache(center, image, slot)%potential_budget => potential_budget
                                 END IF
                                 IF (physical .AND. (coefficients .OR. full_geometry)) THEN
                                    IF (full_geometry) THEN
                                       CALL lattice_center_adjoint_validated(left_frame, center, &
                                                                             [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                             [start_k(block_k), start_k(block_k + 1) - 1], &
                                                                             ao_image, center_images(:, image), fields, &
                                                                             auxiliary_positions(:, site), &
                                                                             transition_augmentation, pot%r, radial_weights, &
                                                                             lebedev_grid(rule)%r, fourpi*lebedev_grid(rule)%w, &
                                                                             coefficient_images, coupled_coefficients, &
                                                                             local, gl_lattice, gr_lattice, .TRUE., local_atoms, &
                                                                             local_cell, local_auxiliary, qentry, &
                                                                             lattice_potentials, cached_fields=field_entry)
                                       atom_geometry(:, :) = atom_geometry + local_atoms
                                       cell_geometry(:, :) = cell_geometry + local_cell
                                       auxiliary_geometry(:, site) = auxiliary_geometry(:, site) + local_auxiliary
                                    ELSE
                                       CALL lattice_center_adjoint_validated(left_frame, center, &
                                                                             [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                             [start_k(block_k), start_k(block_k + 1) - 1], &
                                                                             ao_image, center_images(:, image), fields, &
                                                                             auxiliary_positions(:, site), &
                                                                             transition_augmentation, pot%r, radial_weights, &
                                                                             lebedev_grid(rule)%r, fourpi*lebedev_grid(rule)%w, &
                                                                             coefficient_images, coupled_coefficients, &
                                                                             local, gl_lattice, gr_lattice, .FALSE., &
                                                                             augmentation_integrals=qentry)
                                    END IF
                                 ELSE IF (full_geometry) THEN
                                    CALL qs_upf_inverse_hfx_center_adjoint(left_frame, right_frame, center, &
                                                                           [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                           [start_k(block_k), start_k(block_k + 1) - 1], fields, &
                                                                     auxiliary_positions(:, site), transition_augmentation, pot%r, &
                                                                           radial_weights, lebedev_grid(rule)%r, &
                                                                           fourpi*lebedev_grid(rule)%w, local, gl, gr, &
                                                                           center_images(:, image), auxiliary_images, &
                                                              qcache(center, image, slot), local_atoms, local_cell, local_auxiliary)
                                    atom_geometry(:, :) = atom_geometry + local_atoms
                                    cell_geometry(:, :) = cell_geometry + local_cell
                                    auxiliary_geometry(:, site) = auxiliary_geometry(:, site) + local_auxiliary
                                 ELSE IF (coefficients) THEN
                                    CALL qs_upf_inverse_hfx_center_adjoint(left_frame, right_frame, center, &
                                                                           [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                           [start_k(block_k), start_k(block_k + 1) - 1], fields, &
                                                                     auxiliary_positions(:, site), transition_augmentation, pot%r, &
                                                                           radial_weights, lebedev_grid(rule)%r, &
                                                                           fourpi*lebedev_grid(rule)%w, local, gl, gr, &
                                                                           center_images(:, image), auxiliary_images, &
                                                                           qcache(center, image, slot))
                                 END IF
                                 IF (derivatives) THEN
                                    IF (physical) THEN
                                       CALL qs_upf_inverse_hfx_lattice_center(left_frame, center, &
                                                                              [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                              [start_k(block_k), start_k(block_k + 1) - 1], &
                                                                              ao_image, center_images(:, image), fields, &
                                                                            auxiliary_positions(:, site), transition_augmentation, &
                                                                              pot%r, radial_weights, lebedev_grid(rule)%r, &
                                                                              fourpi*lebedev_grid(rule)%w, correction, dc, &
                                                                              atom_response, cell_response, &
                                                                              auxiliary_positions_response(:, site), &
                                                                             coefficient_images, coupled_coefficients, zero_coupled)
                                    ELSE
                                       CALL qs_upf_inverse_hfx_center(left_frame, right_frame, center, &
                                                                      [start_j(block_j), start_j(block_j + 1) - 1], &
                                                                      [start_k(block_k), start_k(block_k + 1) - 1], fields, &
                                                                     auxiliary_positions(:, site), transition_augmentation, pot%r, &
                                                                radial_weights, lebedev_grid(rule)%r, fourpi*lebedev_grid(rule)%w, &
                                                                    correction, dc, atom_response, cell_response, left_k_response, &
                                                                      right_k_response, zero_left, zero_right, &
                                                                   auxiliary_positions_response(:, site), center_images(:, image), &
                                                                      auxiliary_images, qcache(center, image, slot))
                                    END IF
                                    geometry_response = geometry_response + REAL(SUM(CONJG(local)*dc) + &
                                                                                 SUM(CONJG(factor_covector)*correction), dp)
                                 END IF
                                 IF (PRESENT(left_coefficients_covector)) THEN
                                    left_coefficients_covector(:, start_j(block_j):start_j(block_j + 1) - 1) = &
                                       left_coefficients_covector(:, start_j(block_j):start_j(block_j + 1) - 1) + gl
                                 END IF
                                 IF (PRESENT(right_coefficients_covector)) THEN
                                    right_coefficients_covector(:, start_k(block_k):start_k(block_k + 1) - 1) = &
                                       right_coefficients_covector(:, start_k(block_k):start_k(block_k + 1) - 1) + gr
                                 END IF
                                 IF (PRESENT(coupled_coefficients_covector)) THEN
                                    coupled_coefficients_covector(:, start_j(block_j):start_j(block_j + 1) - 1, :) = &
                                       coupled_coefficients_covector(:, start_j(block_j):start_j(block_j + 1) - 1, :) + gl_lattice
                                    coupled_coefficients_covector(:, start_k(block_k):start_k(block_k + 1) - 1, :) = &
                                       coupled_coefficients_covector(:, start_k(block_k):start_k(block_k + 1) - 1, :) + gr_lattice
                                 END IF
                              END DO
                              DEALLOCATE (radial_weights)
                           END ASSOCIATE
                        END DO
                        DEALLOCATE (local)
                        IF (derivatives) DEALLOCATE (factor_covector, correction, dc)
                     END IF
                     first = last + 1
                  END DO
               END DO
               DEALLOCATE (g)
               IF (ALLOCATED(gl)) DEALLOCATE (gl, gr)
               IF (ALLOCATED(gl_lattice)) DEALLOCATE (gl_lattice, gr_lattice)
            END DO
            IF (ALLOCATED(overlaps)) DEALLOCATE (overlaps)
         END DO
         IF (ALLOCATED(qcache)) DEALLOCATE (qcache)
      END DO
      IF (PRESENT(owner_local)) THEN
         IF (owner_local) THEN
            CPASSERT(physical .AND. full_geometry .AND. .NOT. derivatives)
            RETURN
         END IF
      END IF
      IF (PRESENT(left_coefficients_covector)) CALL covector_real%pgrid%mp_comm_2d%sum(left_coefficients_covector)
      IF (PRESENT(right_coefficients_covector)) CALL covector_real%pgrid%mp_comm_2d%sum(right_coefficients_covector)
      IF (PRESENT(coupled_coefficients_covector)) CALL covector_real%pgrid%mp_comm_2d%sum(coupled_coefficients_covector)
      IF (derivatives) CALL covector_real%pgrid%mp_comm_2d%sum(geometry_response)
      IF (full_geometry) THEN
         CALL covector_real%pgrid%mp_comm_2d%sum(atom_geometry)
         CALL covector_real%pgrid%mp_comm_2d%sum(cell_geometry)
         CALL covector_real%pgrid%mp_comm_2d%sum(auxiliary_geometry)
      END IF
   END SUBROUTINE qs_upf_inverse_hfx_tensor_adjoint

! **************************************************************************************************
!> \brief Prepare the same auxiliary interaction as the native RI integral owner.
!> \param basis ...
!> \param iset ...
!> \param fields ...
!> \param metric Optional native fitting interaction.
! **************************************************************************************************
   SUBROUTINE prepare_auxiliary_fields(basis, iset, fields, metric)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: iset
      TYPE(gaussian_coulomb_fields_type), INTENT(OUT)    :: fields
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: metric

      LOGICAL                                            :: identity

      identity = .FALSE.
      IF (PRESENT(metric)) identity = metric%potential_type == do_potential_id
      CALL gaussian_coulomb_fields_prepare(basis, iset, fields, identity)
      IF (.NOT. PRESENT(metric)) RETURN
      SELECT CASE (metric%potential_type)
      CASE (do_potential_coulomb, do_potential_id)
      CASE (do_potential_long, do_potential_short)
         CALL gaussian_coulomb_fields_screen(fields, metric%omega, metric%potential_type == do_potential_short)
      CASE (do_potential_truncated)
         CALL gaussian_coulomb_fields_truncate(fields, metric%cutoff_radius)
      CASE DEFAULT
         CPABORT("Inverse UPF fitting interaction is not implemented yet")
      END SELECT
   END SUBROUTINE prepare_auxiliary_fields

! **************************************************************************************************
!> \brief Find a tensor-local field cache entry, retaining the exact original evaluation on a miss.
!> \param cache Bounded storage shared by the AO pairs in this tensor call.
!> \param key Center, three integer center translations, auxiliary site and shell.
!> \param nprojector Number of original augmentation projectors.
!> \param nauxiliary Complete auxiliary-shell size, including any RI block boundary.
!> \param derivatives Whether this call needs displacement derivatives.
!> \param ENTRY Cached integrals or a null pointer when the table or payload budget is exhausted.
! **************************************************************************************************
   SUBROUTINE lattice_potential_entry(cache, key, nprojector, nauxiliary, derivatives, ENTRY)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), TARGET                           :: cache
      INTEGER, INTENT(IN)                                :: key(6), nprojector, nauxiliary
      LOGICAL, INTENT(IN)                                :: derivatives
      TYPE(transition_augmentation_type), INTENT(OUT), &
         POINTER                                         :: entry

      INTEGER                                            :: attempt, entry_key(6), i, image, slot
      INTEGER(int_8)                                     :: hash
      REAL(dp)                                           :: words

      NULLIFY (ENTRY)
      entry_key = key
      IF (ASSOCIATED(cache%site_images)) THEN
         ! Atom-specific folding supplies the actual auxiliary-site translations.
         ! Reuse the same relative fields while keeping physical geometry factors outside the cache.
         CPASSERT(cache%natom > 0)
         CPASSERT(key(5) >= 1 .AND. key(5) <= SIZE(cache%site_images, 2))
         entry_key(2:4) = key(2:4) - cache%site_images(:, key(5))
         entry_key(5) = MODULO(key(5) - 1, cache%natom) + 1
      ELSE IF (ASSOCIATED(cache%auxiliary_images)) THEN
         ! A common lattice translation leaves the original Q integral and auxiliary field
         ! unchanged. Only the lookup uses the relative translation. Atomic and cell
         ! contractions still use each center's actual translation and displacement.
         CPASSERT(cache%natom > 0)
         image = (key(5) - 1)/cache%natom + 1
         CPASSERT(image >= 1 .AND. image <= SIZE(cache%auxiliary_images, 2))
         entry_key(2:4) = key(2:4) - cache%auxiliary_images(:, image)
         entry_key(5) = MODULO(key(5) - 1, cache%natom) + 1
      END IF
      IF (.NOT. ALLOCATED(cache%entries)) ALLOCATE (cache%entries(max_cached_lattice_potentials))
      hash = 0_int_8
      DO i = 1, SIZE(entry_key)
         hash = MODULO(31_int_8*hash + INT(entry_key(i), int_8), INT(SIZE(cache%entries), int_8))
      END DO
      slot = INT(hash) + 1
      DO attempt = 1, SIZE(cache%entries)
         IF (ALL(cache%entries(slot)%key == entry_key)) THEN
            ENTRY => cache%entries(slot)%integrals
            RETURN
         END IF
         IF (ALL(cache%entries(slot)%key == 0)) THEN
            ! Keep an empty slot and a bounded load even after many uncached shells.
            IF (cache%entry_count >= SIZE(cache%entries)/2) RETURN
            words = REAL(nprojector, dp)**2*REAL(nauxiliary, dp)
            IF (derivatives) words = 4.0_dp*words
            IF (words > REAL(cache%remaining_words, dp)) RETURN
            cache%remaining_words = cache%remaining_words - INT(words)
            cache%entry_count = cache%entry_count + 1
            cache%entries(slot)%key = entry_key
            ENTRY => cache%entries(slot)%integrals
            entry%potential_budget => cache%potential_words
            RETURN
         END IF
         slot = MODULO(slot, SIZE(cache%entries)) + 1
      END DO
   END SUBROUTINE lattice_potential_entry

! **************************************************************************************************
!> \brief Reuse fixed-geometry projector overlaps and their three Cartesian derivatives.
!>        The center, Gaussian basis and actual relative image fix the complete entry.
!> \param cache Assembly-local fields with the existing shared payload budget.
!> \param key Reconstruction center, Gaussian basis and three relative image components.
!> \param nprojector Number of atomic projectors.
!> \param ngaussian Complete Gaussian basis size at the selected atom.
!> \param ENTRY Cached values or a null pointer when the table or payload budget is exhausted.
! **************************************************************************************************
   SUBROUTINE lattice_projection_entry(cache, key, nprojector, ngaussian, ENTRY)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), TARGET                           :: cache
      INTEGER, INTENT(IN)                                :: key(5), nprojector, ngaussian
      TYPE(lattice_projection_entry_type), INTENT(OUT), &
         POINTER                                         :: entry

      INTEGER                                            :: attempt, i, slot
      INTEGER(int_8)                                     :: hash
      REAL(dp)                                           :: words

      NULLIFY (ENTRY)
      IF (.NOT. ALLOCATED(cache%projections)) ALLOCATE (cache%projections(max_cached_lattice_potentials))
      hash = 0_int_8
      DO i = 1, SIZE(key)
         hash = MODULO(31_int_8*hash + INT(key(i), int_8), INT(SIZE(cache%projections), int_8))
      END DO
      slot = INT(hash) + 1
      DO attempt = 1, SIZE(cache%projections)
         IF (ALL(cache%projections(slot)%key == key)) THEN
            ENTRY => cache%projections(slot)
            RETURN
         END IF
         IF (ALL(cache%projections(slot)%key == 0)) THEN
            IF (cache%projection_count >= SIZE(cache%projections)/2) RETURN
            ! Four complex matrices share the existing field payload, in DP words.
            words = 8.0_dp*REAL(nprojector, dp)*REAL(ngaussian, dp)
            IF (words > REAL(cache%potential_words, dp)) RETURN
            cache%potential_words = cache%potential_words - INT(words)
            cache%projection_count = cache%projection_count + 1
            cache%projections(slot)%key = key
            ENTRY => cache%projections(slot)
            RETURN
         END IF
         slot = MODULO(slot, SIZE(cache%projections)) + 1
      END DO
   END SUBROUTINE lattice_projection_entry

! **************************************************************************************************
!> \brief Find a fixed-geometry linear moment using relative Gaussian and auxiliary images.
!>        Keys contain the reconstruction center, Gaussian range and image, and auxiliary atom,
!>        relative image and shell. A full table or exhausted payload uses the original evaluation.
!> \param cache Assembly-local moments with fixed geometry, coefficients, interaction and quadrature.
!> \param key Complete integer identifiers for one translated three-center moment.
!> \param nprojector Number of original reconstruction functions.
!> \param ngaussian Number of selected Gaussian functions.
!> \param nauxiliary Complete auxiliary-shell size.
!> \param ENTRY Cached moment or a null pointer when no entry can be retained.
!> \param reserved_words Optional payload reserved for other moment types on a cache miss.
! **************************************************************************************************
   SUBROUTINE lattice_moment_entry(cache, key, nprojector, ngaussian, nauxiliary, ENTRY, reserved_words)
      TYPE(lattice_moment_cache_type), INTENT(INOUT), &
         TARGET                                          :: cache
      INTEGER, INTENT(IN)                                :: key(11), nprojector, ngaussian, &
                                                            nauxiliary
      TYPE(linear_moment_type), INTENT(OUT), POINTER     :: entry
      INTEGER, INTENT(IN), OPTIONAL                      :: reserved_words

      INTEGER                                            :: attempt, i, reserved, slot
      INTEGER(int_8)                                     :: hash
      REAL(dp)                                           :: words

      NULLIFY (ENTRY)
      reserved = 0
      IF (PRESENT(reserved_words)) reserved = MAX(0, reserved_words)
      IF (.NOT. ALLOCATED(cache%entries)) THEN
         IF (cache%remaining_words <= 0) RETURN
         ALLOCATE (cache%entries(max_cached_lattice_moments))
      END IF
      hash = 0_int_8
      DO i = 1, SIZE(key)
         hash = MODULO(31_int_8*hash + INT(key(i), int_8), INT(SIZE(cache%entries), int_8))
      END DO
      slot = INT(hash) + 1
      DO attempt = 1, SIZE(cache%entries)
         IF (ALL(cache%entries(slot)%key == key)) THEN
            ENTRY => cache%entries(slot)%integrals
            IF (ALLOCATED(entry%values)) THEN
               CPASSERT(ALL(SHAPE(entry%values) == [nprojector, ngaussian, nauxiliary]))
            END IF
            RETURN
         END IF
         IF (ALL(cache%entries(slot)%key == 0)) THEN
            IF (cache%entry_count >= SIZE(cache%entries)/2) RETURN
            words = 2.0_dp*REAL(nprojector, dp)*REAL(ngaussian, dp)*REAL(nauxiliary, dp)
            IF (words > REAL(cache%remaining_words - reserved, dp)) RETURN
            cache%remaining_words = cache%remaining_words - INT(words)
            cache%entry_count = cache%entry_count + 1
            cache%entries(slot)%key = key
            ENTRY => cache%entries(slot)%integrals
            RETURN
         END IF
         slot = MODULO(slot, SIZE(cache%entries)) + 1
      END DO
   END SUBROUTINE lattice_moment_entry

! **************************************************************************************************
!> \brief Integrate the original Q kernel against one auxiliary shell, retaining its derivatives.
!> \param fields ...
!> \param augmentation ...
!> \param displacement ...
!> \param directions ...
!> \param angular_weights ...
!> \param integrals ...
!> \param derivatives ...
!> \param cell ...
!> \param images ...
! **************************************************************************************************
   SUBROUTINE prepare_transition_augmentation(fields, augmentation, displacement, directions, angular_weights, &
                                              integrals, derivatives, cell, images)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: displacement(3), directions(:, :), &
                                                            angular_weights(:)
      TYPE(transition_augmentation_type), INTENT(INOUT)  :: integrals
      LOGICAL, INTENT(IN)                                :: derivatives
      REAL(dp), INTENT(IN)                               :: cell(3, 3)
      INTEGER, INTENT(IN), OPTIONAL                      :: images(:, :)

      INTEGER                                            :: n, naux

      IF (ALLOCATED(integrals%values)) THEN
         IF (.NOT. derivatives .OR. ALLOCATED(integrals%gradient)) RETURN
      ELSE
         ALLOCATE (integrals%values(augmentation%nproj, augmentation%nproj, fields%nfunction))
      END IF
      n = augmentation%nproj
      naux = fields%nfunction
      IF (derivatives) THEN
         ALLOCATE (integrals%gradient(n, n, naux, 3))
         IF (PRESENT(images)) THEN
            ALLOCATE (integrals%cell_gradient(n, n, naux, 3, 3))
            CALL upf_inverse_exchange_augmentation(fields, augmentation, displacement, directions, angular_weights, &
                                                   integrals%values, augmentation_derivative=integrals%gradient, &
                                                   auxiliary_cell=cell, auxiliary_images=images, &
                                                   cell_derivative=integrals%cell_gradient)
         ELSE
            CALL upf_inverse_exchange_augmentation(fields, augmentation, displacement, directions, angular_weights, &
                                                   integrals%values, augmentation_derivative=integrals%gradient)
         END IF
      ELSE
         IF (PRESENT(images)) THEN
            CALL upf_inverse_exchange_augmentation(fields, augmentation, displacement, directions, angular_weights, &
                                                   integrals%values, auxiliary_cell=cell, auxiliary_images=images)
         ELSE
            CALL upf_inverse_exchange_augmentation(fields, augmentation, displacement, directions, angular_weights, &
                                                   integrals%values)
         END IF
      END IF
   END SUBROUTINE prepare_transition_augmentation

! **************************************************************************************************
!> \brief Retain auxiliary fields on the active radial rows for reuse across AO blocks.
!>        The caller owns one workspace per center/image and RI shell at one geometry. All
!>        entries in its RI block share a bounded budget in real words. An exhausted budget
!>        leaves the original pointwise evaluation available. Gradients can be added later.
!> \param cache ...
!> \param fields ...
!> \param r ...
!> \param radial_weights ...
!> \param directions ...
!> \param position ...
!> \param auxiliary_center ...
!> \param radius ...
!> \param cell ...
!> \param auxiliary_images ...
!> \param gradients ...
! **************************************************************************************************
   SUBROUTINE prepare_transition_potentials(cache, fields, r, radial_weights, directions, position, &
                                            auxiliary_center, radius, cell, auxiliary_images, gradients)
      TYPE(transition_augmentation_type), &
         INTENT(INOUT), TARGET                           :: cache
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), position(3), &
                                                            auxiliary_center(3), radius, cell(3, 3)
      INTEGER, INTENT(IN), OPTIONAL                      :: auxiliary_images(:, :)
      LOGICAL, INTENT(IN)                                :: gradients

      INTEGER                                            :: ia, ir, nang, naux, ncomponent, nrow, row
      LOGICAL                                            :: new_gradients, new_values
      REAL(dp)                                           :: point(3), value_words, words
      REAL(dp), ALLOCATABLE                              :: displacement(:, :)
      REAL(dp), POINTER :: cached_cell_gradient(:, :, :, :, :), cached_gradient(:, :, :, :), &
         cached_values(:, :, :)

      IF (.NOT. ASSOCIATED(cache%potential_budget)) RETURN
      CPASSERT(cache%potential_budget >= 0)
      nang = SIZE(directions, 2)
      naux = fields%nfunction
      nrow = COUNT(r < radius .AND. radial_weights /= 0.0_dp)
      IF (nrow == 0) RETURN
      new_values = .NOT. ALLOCATED(cache%potential_fields)
      new_gradients = gradients
      IF (.NOT. new_values) THEN
         CPASSERT(ALL(cache%potential_fields%shape == [nang, naux, nrow]))
         new_gradients = gradients .AND. .NOT. ALLOCATED(cache%potential_fields%gradient)
         IF (cache%potential_fields%zero_values .AND. new_gradients) new_values = .TRUE.
      END IF
      IF (.NOT. (new_values .OR. new_gradients)) RETURN
      ncomponent = 0
      IF (new_values) ncomponent = 1
      IF (new_gradients) THEN
         ncomponent = ncomponent + 3
         IF (PRESENT(auxiliary_images)) ncomponent = ncomponent + 9
      END IF
      ! Compare before converting to an integer, avoiding overflow for an uncached large shell.
      value_words = REAL(nang, dp)*REAL(naux, dp)*REAL(nrow, dp)
      words = value_words*REAL(ncomponent, dp)
      IF (words > REAL(cache%potential_budget, dp)) RETURN
      IF (new_values) THEN
         IF (.NOT. ALLOCATED(cache%potential_fields)) ALLOCATE (cache%potential_fields)
         cache%potential_fields%shape = [nang, naux, nrow]
         cache%potential_fields%zero_values = .FALSE.
         ALLOCATE (cache%potential_fields%values(nang, naux, nrow))
      END IF
      IF (new_gradients) THEN
         ALLOCATE (cache%potential_fields%gradient(3, naux, nang, nrow))
         IF (PRESENT(auxiliary_images)) ALLOCATE (cache%potential_fields%cell_gradient(3, 3, naux, nang, nrow))
      END IF
      cache%potential_budget = cache%potential_budget - INT(words)
      cached_values => cache%potential_fields%values
      IF (new_gradients) THEN
         cached_gradient => cache%potential_fields%gradient
         IF (PRESENT(auxiliary_images)) cached_cell_gradient => cache%potential_fields%cell_gradient
      END IF
      IF (.NOT. PRESENT(auxiliary_images)) ALLOCATE (displacement(3, nang))
      row = 0
      DO ir = 1, SIZE(r)
         IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
         row = row + 1
         IF (.NOT. PRESENT(auxiliary_images)) THEN
            DO ia = 1, nang
               displacement(:, ia) = (position + r(ir)*directions(:, ia)) - auxiliary_center
            END DO
            IF (new_gradients) THEN
               CALL gaussian_coulomb_fields_evaluate_batch(fields, displacement, cached_values(:, :, row), &
                                                           cached_gradient(:, :, :, row))
            ELSE
               CALL gaussian_coulomb_fields_evaluate_batch(fields, displacement, cached_values(:, :, row))
            END IF
            CYCLE
         END IF
         DO ia = 1, nang
            point = position + r(ir)*directions(:, ia)
            IF (new_gradients) THEN
               CALL gaussian_coulomb_fields_periodic(fields, point - auxiliary_center, cell, auxiliary_images, &
                                                     cached_values(ia, :, row), cached_gradient(:, :, ia, row), &
                                                     cached_cell_gradient(:, :, :, ia, row))
            ELSE
               CALL gaussian_coulomb_fields_periodic(fields, point - auxiliary_center, cell, auxiliary_images, &
                                                     cached_values(ia, :, row))
            END IF
         END DO
      END DO
      ! Only value-only tables are compressed. A derivative request restores the ordinary
      ! storage above or falls back to the original uncached evaluation when it does not fit.
      IF (.NOT. gradients) THEN
         IF (ALL(cache%potential_fields%values == 0.0_dp)) THEN
            DEALLOCATE (cache%potential_fields%values)
            cache%potential_fields%zero_values = .TRUE.
            cache%potential_budget = cache%potential_budget + INT(value_words)
         END IF
      END IF
   END SUBROUTINE prepare_transition_potentials

! **************************************************************************************************
!> \brief Read a retained potential, including a compact table of exact zeros.
!> \param cache Prepared potential table at the fixed geometry and quadrature.
!> \param point Angular point index.
!> \param row Radial row index.
!> \param values Complete auxiliary-shell values at this point.
! **************************************************************************************************
   PURE SUBROUTINE transition_potential_point(cache, point, row, values)
      TYPE(transition_potential_type), INTENT(IN)        :: cache
      INTEGER, INTENT(IN)                                :: point, row
      REAL(dp), INTENT(OUT)                              :: values(:)

      IF (cache%zero_values) THEN
         values = 0.0_dp
      ELSE
         values(:) = cache%values(point, :, row)
      END IF
   END SUBROUTINE transition_potential_point

! **************************************************************************************************
!> \brief Prepare PAW valence transition kernels without changing original compensation data.
!> \param kinds Original datasets and prepared projectors.
!> \param frame Selected reconstruction centers.
!> \param augmentation Per-kind AE-minus-PS products. Non-PAW entries remain empty.
! **************************************************************************************************
   SUBROUTINE prepare_paw_transitions(kinds, frame, augmentation)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      TYPE(uspp_augmentation_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: augmentation(:)

      INTEGER                                            :: center, kind

      ALLOCATE (augmentation(SIZE(kinds)))
      DO center = 1, SIZE(frame%center_kinds)
         kind = frame%center_kinds(center)
         CPASSERT(ASSOCIATED(kinds(kind)%sgp_potential))
         CPASSERT(ALLOCATED(kinds(kind)%sgp_potential%upf_data))
         IF (.NOT. kinds(kind)%sgp_potential%upf_data%is_paw) CYCLE
         IF (augmentation(kind)%nproj > 0) CYCLE
         CALL paw_valence_augmentation_init(kinds(kind)%sgp_potential%upf_data, &
                                            kinds(kind)%sgp_potential%upf_projectors, augmentation(kind))
      END DO
   END SUBROUTINE prepare_paw_transitions

! **************************************************************************************************
!> \brief Common original RI-site and AO partitions for the forward tensor and its adjoint.
!> \param left_frame ...
!> \param right_frame ...
!> \param auxiliary_bases ...
!> \param tensor ...
!> \param nblks ...
!> \param sizes_i ...
!> \param sizes_j ...
!> \param sizes_k ...
!> \param start_i ...
!> \param start_j ...
!> \param start_k ...
!> \param auxiliary_start ...
!> \param maxl ...
! **************************************************************************************************
   SUBROUTINE tensor_partition(left_frame, right_frame, auxiliary_bases, tensor, nblks, sizes_i, sizes_j, sizes_k, &
                               start_i, start_j, start_k, auxiliary_start, maxl)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: auxiliary_bases(:)
      TYPE(dbt_type), INTENT(IN)                         :: tensor
      INTEGER, INTENT(OUT)                               :: nblks(3)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: sizes_i(:), sizes_j(:), sizes_k(:), &
                                                            start_i(:), start_j(:), start_k(:), &
                                                            auxiliary_start(:)
      INTEGER, INTENT(OUT)                               :: maxl

      INTEGER                                            :: i, j, k, site

      CALL dbt_get_info(tensor, nblks_total=nblks)
      ALLOCATE (sizes_i(nblks(1)), sizes_j(nblks(2)), sizes_k(nblks(3)), &
                start_i(nblks(1) + 1), start_j(nblks(2) + 1), start_k(nblks(3) + 1), &
                auxiliary_start(SIZE(auxiliary_bases) + 1))
      CALL dbt_get_info(tensor, blk_size_1=sizes_i, blk_size_2=sizes_j, blk_size_3=sizes_k)
      start_i(1) = 1
      start_j(1) = 1
      start_k(1) = 1
      DO i = 1, nblks(1)
         start_i(i + 1) = start_i(i) + sizes_i(i)
      END DO
      DO j = 1, nblks(2)
         start_j(j + 1) = start_j(j) + sizes_j(j)
      END DO
      DO k = 1, nblks(3)
         start_k(k + 1) = start_k(k) + sizes_k(k)
      END DO
      CPASSERT(start_j(nblks(2) + 1) - 1 == SIZE(left_frame%coefficients, 2))
      CPASSERT(start_k(nblks(3) + 1) - 1 == SIZE(right_frame%coefficients, 2))
      auxiliary_start(1) = 1
      maxl = 0
      DO site = 1, SIZE(auxiliary_bases)
         CPASSERT(ASSOCIATED(auxiliary_bases(site)%gto_basis_set))
         ASSOCIATE (basis => auxiliary_bases(site)%gto_basis_set)
            auxiliary_start(site + 1) = auxiliary_start(site) + basis%nsgf
            maxl = MAX(maxl, MAXVAL(basis%lmax))
         END ASSOCIATE
      END DO
      CPASSERT(auxiliary_start(SIZE(auxiliary_bases) + 1) == start_i(nblks(1) + 1))
   END SUBROUTINE tensor_partition

! **************************************************************************************************
!> \brief Check identical native block shapes and ownership for paired real tensors.
!> \param reference ...
!> \param TARGET ...
!> \param match_owners Require identical ownership by default. Independent AO images
!>        can use different distributions on the same process grid.
! **************************************************************************************************
   SUBROUTINE matching_tensor(reference, TARGET, match_owners)
      TYPE(dbt_type), INTENT(IN)                         :: reference, TARGET
      LOGICAL, INTENT(IN), OPTIONAL                      :: match_owners

      INTEGER                                            :: i, j, k, nr(3), nt(3), owner_r, owner_t
      INTEGER, ALLOCATABLE                               :: ri(:), rj(:), rk(:), ti(:), tj(:), tk(:)

      CALL dbt_get_info(reference, nblks_total=nr)
      CALL dbt_get_info(TARGET, nblks_total=nt)
      CPASSERT(ALL(nr == nt))
      ALLOCATE (ri(nr(1)), rj(nr(2)), rk(nr(3)), ti(nt(1)), tj(nt(2)), tk(nt(3)))
      CALL dbt_get_info(reference, blk_size_1=ri, blk_size_2=rj, blk_size_3=rk)
      CALL dbt_get_info(TARGET, blk_size_1=ti, blk_size_2=tj, blk_size_3=tk)
      CPASSERT(ALL(ri == ti) .AND. ALL(rj == tj) .AND. ALL(rk == tk))
      CPASSERT(reference%pgrid%mp_comm_2d%mepos == target%pgrid%mp_comm_2d%mepos)
      CPASSERT(reference%pgrid%mp_comm_2d%num_pe == target%pgrid%mp_comm_2d%num_pe)
      IF (PRESENT(match_owners)) THEN
         IF (.NOT. match_owners) RETURN
      END IF
      DO i = 1, nr(1)
      DO j = 1, nr(2)
      DO k = 1, nr(3)
         CALL dbt_get_stored_coordinates(reference, [i, j, k], owner_r)
         CALL dbt_get_stored_coordinates(TARGET, [i, j, k], owner_t)
         CPASSERT(owner_r == owner_t)
      END DO
      END DO
      END DO
   END SUBROUTINE matching_tensor

! **************************************************************************************************
!> \brief One original center/image contribution to an RI shell and selected native AO block.
!>        Sum over original centers/images and add the ordinary Gaussian three-center integrals.
!>        The soft-minus-Gaussian product is
!>        1/2 [d_left^* (s_right+chi_right) + (s_left+chi_left)^* d_right].
!>        The original Q contribution is added independently. Radial rows are bounded by the
!>        exact support of Delta, including its full nonzero tail. No numerical cutoff is applied.
!> \param left_frame ...
!> \param right_frame ...
!> \param center Common native center index in both frames.
!> \param left_range Contiguous native left AO indices, inclusive.
!> \param right_range Contiguous native right AO indices, inclusive.
!> \param fields Owned Coulomb potentials of the native RI shell.
!> \param auxiliary_center Cartesian position of the selected RI Gaussian image.
!> \param augmentation Original Q in the native magnetic-projector order.
!> \param r Complete original radial mesh for Delta.
!> \param radial_weights Fixed original radial measure, including r**2.
!> \param directions Unit angular directions, indexed (axis,point).
!> \param angular_weights Angular weights, summing to 4*pi.
!> \param integral New rectangular (left AO,right AO,RI function) correction.
!> \param response Optional new joint geometry/Bloch response, with all response inputs.
!> \param atom_response Cartesian motion of every native atom, including Gaussian centers.
!> \param cell_response Cartesian lattice motion.
!> \param left_k_response ...
!> \param right_k_response ...
!> \param left_coefficients_response dW from the original defining left frame.
!> \param right_coefficients_response dW from the original defining right frame.
!> \param auxiliary_response Cartesian motion of the RI Gaussian image.
!> \param image_shift Original center's integer image, zero by default.
!> \param auxiliary_images Optional fixed auxiliary Gaussian images, at fixed Gamma.
!> \param augmentation_integrals Optional workspace valid for this center/image, geometry and RI shell.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_center(left_frame, right_frame, center, left_range, right_range, fields, &
                                        auxiliary_center, augmentation, r, radial_weights, directions, angular_weights, &
                                        integral, response, atom_response, cell_response, left_k_response, right_k_response, &
                                        left_coefficients_response, right_coefficients_response, auxiliary_response, image_shift, &
                                        auxiliary_images, augmentation_integrals)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            left_k_response(3), right_k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL :: left_coefficients_response(:, :), &
         right_coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: auxiliary_response(3)
      INTEGER, INTENT(IN), OPTIONAL                      :: image_shift(3), auxiliary_images(:, :)
      TYPE(transition_augmentation_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: augmentation_integrals

      COMPLEX(dp)                                        :: dphase, phase
      COMPLEX(dp), ALLOCATABLE :: block(:, :), cl(:, :), cr(:, :), dl(:, :), dq(:, :), dr(:, :), &
         fcl(:, :), fcr(:, :), fdl(:, :), fdr(:, :), q(:, :), work(:, :)
      INTEGER                                            :: atom, aux, axis, ia, ir, j, kind, nang, &
                                                            naux, nl, nr, p, projectors, row, &
                                                            shift(3), t
      LOGICAL                                            :: cached, derivatives
      REAL(dp)                                           :: dposition(3), position(3), radius, scale
      REAL(dp), ALLOCATABLE :: dpoints(:, :), points(:, :), potential_cell_gradients(:, :, :, :), &
         potential_gradients(:, :, :), potential_responses(:, :), potentials(:, :), &
         weighted_potential(:), weights(:)
      TYPE(inverse_field_workspace_type)                 :: left_fields, right_fields
      TYPE(transition_augmentation_type), POINTER        :: qi
      TYPE(transition_augmentation_type), TARGET         :: temporary_augmentation

      IF (PRESENT(auxiliary_images)) THEN
         CPASSERT(SIZE(auxiliary_images, 1) == 3)
         CPASSERT(ALL(left_frame%reduced_k == 0.0_dp))
         CPASSERT(ALL(right_frame%reduced_k == 0.0_dp))
      END IF
      CPASSERT(center >= 1 .AND. center <= SIZE(left_frame%center_atoms))
      CPASSERT(center <= SIZE(right_frame%center_atoms))
      atom = left_frame%center_atoms(center)
      kind = left_frame%center_kinds(center)
      IF (.NOT. (right_frame%center_atoms(center) == atom .AND. right_frame%center_kinds(center) == kind)) THEN
         CPABORT("Inconsistent transition center")
      END IF
      CPASSERT(ALL(SHAPE(left_frame%positions) == SHAPE(right_frame%positions)))
      CPASSERT(ALL(left_frame%positions == right_frame%positions))
      CPASSERT(ALL(left_frame%cell == right_frame%cell))
      CPASSERT(ALL(left_frame%periodicity == right_frame%periodicity))
      CPASSERT(left_range(1) >= 1)
      CPASSERT(left_range(2) <= SIZE(left_frame%coefficients, 2))
      CPASSERT(right_range(1) >= 1)
      CPASSERT(right_range(2) <= SIZE(right_frame%coefficients, 2))
      nl = left_range(2) - left_range(1) + 1
      nr = right_range(2) - right_range(1) + 1
      nang = SIZE(angular_weights)
      naux = fields%nfunction
      CPASSERT(nl > 0 .AND. nr > 0 .AND. nang > 0 .AND. naux > 0)
      CPASSERT(ALL(SHAPE(integral) == [nl, nr, naux]))
      CPASSERT(SIZE(r) >= 3 .AND. SIZE(radial_weights) == SIZE(r))
      CPASSERT(ALL(r >= 0.0_dp) .AND. ALL(r(2:) > r(:SIZE(r) - 1)))
      CPASSERT(ALL(SHAPE(directions) == [3, nang]))
      CPASSERT(ABS(SUM(angular_weights) - fourpi) <= 1.0e-10_dp)
      CPASSERT(MAXVAL(ABS(SUM(directions**2, DIM=1) - 1.0_dp)) <= 1.0e-12_dp)
      projectors = left_frame%projector_last(center) - left_frame%projector_first(center) + 1
      IF (.NOT. (projectors == right_frame%projector_last(center) - right_frame%projector_first(center) + 1)) THEN
         CPABORT("Inconsistent transition projector count")
      END IF
      CPASSERT(augmentation%nproj == 0 .OR. augmentation%nproj == projectors)
      shift = 0
      IF (PRESENT(image_shift)) shift = image_shift
      CPASSERT(ALL(shift*left_frame%periodicity == shift))
      position = left_frame%positions(:, atom) + MATMUL(left_frame%cell, REAL(shift, dp))
      derivatives = PRESENT(response)
      IF (derivatives) THEN
         CPASSERT(ALL(SHAPE(response) == SHAPE(integral)))
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(PRESENT(left_k_response) .AND. PRESENT(right_k_response))
         IF (PRESENT(auxiliary_images)) THEN
            CPASSERT(ALL(left_k_response == 0.0_dp))
            CPASSERT(ALL(right_k_response == 0.0_dp))
         END IF
         IF (.NOT. (PRESENT(left_coefficients_response) .AND. PRESENT(right_coefficients_response))) THEN
            CPABORT("Both coefficient responses are required")
         END IF
         CPASSERT(PRESENT(auxiliary_response))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(left_frame%positions)))
         IF (.NOT. ALL(SHAPE(left_coefficients_response) == SHAPE(left_frame%coefficients))) THEN
            CPABORT("Inconsistent left coefficient response")
         END IF
         IF (.NOT. ALL(SHAPE(right_coefficients_response) == SHAPE(right_frame%coefficients))) THEN
            CPABORT("Inconsistent right coefficient response")
         END IF
         dposition = atom_response(:, atom) + MATMUL(cell_response, REAL(shift, dp))
         response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      integral = CMPLX(0.0_dp, 0.0_dp, dp)
      ALLOCATE (points(3, nang), potentials(nang, naux), weights(nang), weighted_potential(nang), work(nang, nr), block(nl, nr))
      IF (derivatives) THEN
         ALLOCATE (dpoints(3, nang), potential_gradients(3, naux, nang), potential_responses(nang, naux))
         IF (PRESENT(auxiliary_images)) ALLOCATE (potential_cell_gradients(3, 3, naux, nang))
         DO ia = 1, nang
            dpoints(:, ia) = dposition
         END DO
      END IF
      radius = MAX(left_frame%delta_cache(kind)%radius, right_frame%delta_cache(kind)%radius)
      CPASSERT(r(SIZE(r)) >= radius)
      qi => temporary_augmentation
      IF (PRESENT(augmentation_integrals)) qi => augmentation_integrals
      CALL prepare_transition_potentials(qi, fields, r, radial_weights, directions, position, auxiliary_center, &
                                         radius, left_frame%cell, auxiliary_images, derivatives)
      cached = ALLOCATED(qi%potential_fields)
      IF (cached .AND. derivatives) cached = ALLOCATED(qi%potential_fields%gradient)
      row = 0
      DO ir = 1, SIZE(r)
         IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
         row = row + 1
         DO ia = 1, nang
            points(:, ia) = position + r(ir)*directions(:, ia)
         END DO
         weights(:) = 0.5_dp*radial_weights(ir)*angular_weights
         CALL residual_fields(left_frame, center, left_range, points, cl, dl, fcl, fdl, &
                              dpoints, atom_response, cell_response, left_k_response, left_coefficients_response, &
                              derivatives, shift, left_fields)
         CALL residual_fields(right_frame, center, right_range, points, cr, dr, fcr, fdr, &
                              dpoints, atom_response, cell_response, right_k_response, right_coefficients_response, &
                              derivatives, shift, right_fields)
         DO ia = 1, nang
            IF (derivatives) THEN
               IF (cached) THEN
                  CALL transition_potential_point(qi%potential_fields, ia, row, potentials(ia, :))
                  potential_gradients(:, :, ia) = qi%potential_fields%gradient(:, :, ia, row)
                  IF (PRESENT(auxiliary_images)) THEN
                     potential_cell_gradients(:, :, :, ia) = qi%potential_fields%cell_gradient(:, :, :, ia, row)
                  END IF
               ELSE IF (PRESENT(auxiliary_images)) THEN
                  CALL gaussian_coulomb_fields_periodic(fields, points(:, ia) - auxiliary_center, left_frame%cell, &
                                                        auxiliary_images, potentials(ia, :), potential_gradients(:, :, ia), &
                                                        potential_cell_gradients(:, :, :, ia))
               ELSE
                  CALL gaussian_coulomb_fields_evaluate(fields, points(:, ia) - auxiliary_center, &
                                                        potentials(ia, :), potential_gradients(:, :, ia))
               END IF
               potential_responses(ia, :) = MATMUL(dposition - auxiliary_response, potential_gradients(:, :, ia))
               IF (PRESENT(auxiliary_images)) THEN
                  DO j = 1, 3
                     DO axis = 1, 3
                        potential_responses(ia, :) = potential_responses(ia, :) + &
                                                     cell_response(axis, j)*potential_cell_gradients(axis, j, :, ia)
                     END DO
                  END DO
               END IF
            ELSE
               IF (cached) THEN
                  CALL transition_potential_point(qi%potential_fields, ia, row, potentials(ia, :))
               ELSE IF (PRESENT(auxiliary_images)) THEN
                  CALL gaussian_coulomb_fields_periodic(fields, points(:, ia) - auxiliary_center, left_frame%cell, &
                                                        auxiliary_images, potentials(ia, :))
               ELSE
                  CALL gaussian_coulomb_fields_evaluate(fields, points(:, ia) - auxiliary_center, potentials(ia, :))
               END IF
            END IF
         END DO
         DO aux = 1, naux
            weighted_potential(:) = weights*potentials(:, aux)
            DO j = 1, nr
               work(:, j) = cr(:, j)*weighted_potential
            END DO
            CALL field_product(dl, work, block, .FALSE., .TRUE., .FALSE.)
            DO j = 1, nr
               work(:, j) = dr(:, j)*weighted_potential
            END DO
            integral(:, :, aux) = integral(:, :, aux) + block
            CALL field_product(cl, work, integral(:, :, aux), .TRUE., .TRUE., .FALSE.)
            IF (.NOT. derivatives) CYCLE
            CALL field_product(fcl, work, block, .FALSE., .TRUE., .FALSE.)
            DO j = 1, nr
               work(:, j) = fdr(:, j)*weighted_potential
            END DO
            CALL field_product(cl, work, block, .TRUE., .TRUE., .FALSE.)
            DO j = 1, nr
               work(:, j) = cr(:, j)*weighted_potential
            END DO
            CALL field_product(fdl, work, block, .TRUE., .TRUE., .FALSE.)
            DO j = 1, nr
               work(:, j) = fcr(:, j)*weighted_potential
            END DO
            CALL field_product(dl, work, block, .TRUE., .TRUE., .FALSE.)
            DO ia = 1, nang
               scale = weights(ia)*potential_responses(ia, aux)
               work(ia, :) = scale*cr(ia, :)
            END DO
            CALL field_product(dl, work, block, .TRUE., .TRUE., .FALSE.)
            DO ia = 1, nang
               scale = weights(ia)*potential_responses(ia, aux)
               work(ia, :) = scale*dr(ia, :)
            END DO
            response(:, :, aux) = response(:, :, aux) + block
            CALL field_product(cl, work, response(:, :, aux), .TRUE., .TRUE., .FALSE.)
         END DO
      END DO
      IF (augmentation%nproj == 0) RETURN
      ALLOCATE (q(projectors, projectors), dq(projectors, projectors))
      CALL prepare_transition_augmentation(fields, augmentation, position - auxiliary_center, directions, angular_weights, &
                                           qi, derivatives, left_frame%cell, auxiliary_images)
      phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(right_frame%reduced_k - left_frame%reduced_k, REAL(shift, dp)), dp))
      IF (derivatives) dphase = phase*CMPLX(0.0_dp, &
                                            twopi*DOT_PRODUCT(right_k_response - left_k_response, REAL(shift, dp)), dp)
      p = left_frame%projector_first(center)
      t = right_frame%projector_first(center)
      ASSOCIATE (wl => left_frame%coefficients(p:p + projectors - 1, left_range(1):left_range(2)), &
                 wr => right_frame%coefficients(t:t + projectors - 1, right_range(1):right_range(2)))
         DO aux = 1, naux
            q(:, :) = phase*qi%values(:, :, aux)
            integral(:, :, aux) = integral(:, :, aux) + MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(q, wr))
            IF (.NOT. derivatives) CYCLE
            dq(:, :) = dphase*qi%values(:, :, aux)
            DO ia = 1, 3
               dq(:, :) = dq + phase*qi%gradient(:, :, aux, ia)*(dposition(ia) - auxiliary_response(ia))
            END DO
            IF (PRESENT(auxiliary_images)) THEN
               DO j = 1, 3
                  DO axis = 1, 3
                     dq(:, :) = dq + phase*qi%cell_gradient(:, :, aux, axis, j)*cell_response(axis, j)
                  END DO
               END DO
            END IF
            response(:, :, aux) = response(:, :, aux) + MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(dq, wr)) + &
                           MATMUL(CONJG(TRANSPOSE(left_coefficients_response(p:p + projectors - 1, left_range(1):left_range(2)))), &
                                         MATMUL(q, wr)) + &
                                  MATMUL(CONJG(TRANSPOSE(wl)), &
                                        MATMUL(q, right_coefficients_response(t:t + projectors - 1, right_range(1):right_range(2))))
         END DO
      END ASSOCIATE
   END SUBROUTINE qs_upf_inverse_hfx_center

! **************************************************************************************************
!> \brief One unphased transition correction for Gaussian AO images 0 and R and center image T.
!>        DIRECT retains the original Q. INVERSE_1C also retains both Gaussian/Delta products
!>        and the Delta/Delta product. Its disjoint reconstruction domains are checked when
!>        preparing the frame. The general inverse requires its complete lattice transformation.
!>        The native RI owner must sum centers/images before fitting or filtering this correction.
!> \param frame Prepared original DIRECT or INVERSE_1C data and unshifted Gaussian centers.
!> \param center Original center index.
!> \param left_range Selected Gaussian AO columns in image 0.
!> \param right_range Selected Gaussian AO columns in image R.
!> \param ao_image Fixed integer right Gaussian image R.
!> \param center_image Fixed integer reconstruction image T.
!> \param fields Coulomb potentials of the native RI shell.
!> \param auxiliary_center Actual Cartesian RI image position.
!> \param augmentation Original transition augmentation in magnetic-projector order.
!> \param r Complete original radial mesh.
!> \param radial_weights Original radial measure including r**2.
!> \param directions Unit angular directions.
!> \param angular_weights Angular weights summing to 4*pi.
!> \param integral Rectangular AO/RI correction without Bloch phases or occupations.
!> \param response Optional complete atomic/cell/RI-image response at fixed image indices.
!> \param atom_response Motion of unshifted atom centers.
!> \param cell_response Motion of the lattice vectors.
!> \param auxiliary_response Motion of the actual RI image position.
!> \param coefficient_images Coupled physical translations, required for general INVERSE.
!> \param coupled_coefficients Full projector/AO W_Q in coefficient-image order.
!> \param coupled_response Complete coupled dW_Q, required for a general inverse response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_center(frame, center, left_range, right_range, ao_image, center_image, &
                                                fields, auxiliary_center, augmentation, r, radial_weights, &
                                                directions, angular_weights, integral, response, atom_response, &
                                                cell_response, auxiliary_response, &
                                                coefficient_images, coupled_coefficients, coupled_response)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2), &
                                                            ao_image(3), center_image(3)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            auxiliary_response(3)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)

      TYPE(lattice_overlap_type)                         :: overlaps

      CALL check_coupled_lattice(frame, coefficient_images, coupled_coefficients, coupled_response, PRESENT(response))
      CALL lattice_center_with_overlaps(frame, center, left_range, right_range, ao_image, center_image, &
                                        fields, auxiliary_center, augmentation, r, radial_weights, directions, &
                                        angular_weights, integral, response, atom_response, cell_response, &
                                        auxiliary_response, overlaps, coefficient_images, coupled_coefficients, coupled_response)
   END SUBROUTINE qs_upf_inverse_hfx_lattice_center

! **************************************************************************************************
!> \brief Reverse one physical lattice-center correction into the shared coupled coefficients.
!>        The pairing is Re sum(conjg(G)*dI). The left/right outputs retain all projector rows
!>        and physical coefficient images, with their respective selected AO columns. Complete
!>        soft-field variations include other centers and translations. Original Q is independent
!>        of the reconstruction and contributes to both coefficient factors. Geometry and radial
!>        data are fixed. No reciprocal phases, occupations, fitting factors or MPI reductions
!>        are added. The caller combines both AO selections and applies the defining inverse adjoint.
!> \param frame ...
!> \param center ...
!> \param left_range ...
!> \param right_range ...
!> \param ao_image Physical right AO translation R.
!> \param center_image Physical reconstruction translation T.
!> \param fields Native auxiliary Coulomb shell.
!> \param auxiliary_center Actual auxiliary Cartesian position.
!> \param augmentation Original USPP Q or original PAW valence AE-minus-PS augmentation.
!> \param r ...
!> \param radial_weights ...
!> \param directions ...
!> \param angular_weights ...
!> \param coefficient_images Physical coefficient domain D.
!> \param coupled_coefficients Complete W_Q, with zero coefficients outside D.
!> \param covector Integral derivative in (left AO,right AO,auxiliary) order.
!> \param left_coefficients_covector ...
!> \param right_coefficients_covector ...
!> \param atom_geometry Optional full native-center derivative at fixed coupled coefficients.
!> \param cell_geometry Optional lattice derivative at fixed native and auxiliary Cartesian centers.
!> \param auxiliary_geometry Optional derivative of the independent auxiliary Cartesian center.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_lattice_center_adjoint(frame, center, left_range, right_range, ao_image, center_image, &
                                                        fields, auxiliary_center, augmentation, r, radial_weights, &
                                                        directions, angular_weights, coefficient_images, &
                                                        coupled_coefficients, covector, left_coefficients_covector, &
                                                        right_coefficients_covector, atom_geometry, cell_geometry, &
                                                        auxiliary_geometry)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2), &
                                                            ao_image(3), center_image(3)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      INTEGER, INTENT(IN)                                :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coupled_coefficients(:, :, :), &
                                                            covector(:, :, :)
      COMPLEX(dp), INTENT(OUT) :: left_coefficients_covector(:, :, :), &
         right_coefficients_covector(:, :, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3), &
                                                            auxiliary_geometry(3)

      CALL check_coupled_lattice(frame, coefficient_images, coupled_coefficients, derivatives=.FALSE.)
      CALL lattice_center_adjoint_validated(frame, center, left_range, right_range, ao_image, center_image, &
                                            fields, auxiliary_center, augmentation, r, radial_weights, &
                                            directions, angular_weights, coefficient_images, coupled_coefficients, &
                                            covector, left_coefficients_covector, right_coefficients_covector, .FALSE., &
                                            atom_geometry, cell_geometry, auxiliary_geometry)
   END SUBROUTINE qs_upf_inverse_hfx_lattice_center_adjoint

! **************************************************************************************************
!> \brief Reverse one center after the public caller validates the common coefficient domain.
!>        Center, AO, quadrature and geometry-output checks remain local to this integral.
!> \param frame ...
!> \param center ...
!> \param left_range ...
!> \param right_range ...
!> \param ao_image ...
!> \param center_image ...
!> \param fields ...
!> \param auxiliary_center ...
!> \param augmentation ...
!> \param r ...
!> \param radial_weights ...
!> \param directions ...
!> \param angular_weights ...
!> \param coefficient_images ...
!> \param coupled_coefficients ...
!> \param covector ...
!> \param left_coefficients_covector ...
!> \param right_coefficients_covector ...
!> \param combine_identical_blocks Allow the field derivatives of an identical AO block and image
!>        to be returned together in the left coefficient output. The caller adds both outputs
!>        to the same coefficient slice in this case.
!> \param atom_geometry ...
!> \param cell_geometry ...
!> \param auxiliary_geometry ...
!> \param augmentation_integrals Optional fields and Q integrals at this fixed center, image and auxiliary shell.
!> \param projection_cache Fixed-geometry hard-projector overlaps for the local geometry transpose.
!> \param cached_fields Optional orbital fields for this AO block pair and reconstruction image, shared across RI shells.
! **************************************************************************************************
   SUBROUTINE lattice_center_adjoint_validated(frame, center, left_range, right_range, ao_image, center_image, &
                                               fields, auxiliary_center, augmentation, r, radial_weights, &
                                               directions, angular_weights, coefficient_images, &
                                               coupled_coefficients, covector, left_coefficients_covector, &
                                               right_coefficients_covector, combine_identical_blocks, atom_geometry, &
                                               cell_geometry, auxiliary_geometry, augmentation_integrals, &
                                               projection_cache, cached_fields)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2), &
                                                            ao_image(3), center_image(3)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL :: left_coefficients_covector(:, :, :), &
         right_coefficients_covector(:, :, :)
      LOGICAL, INTENT(IN)                                :: combine_identical_blocks
      REAL(dp), INTENT(OUT), OPTIONAL                    :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3), &
                                                            auxiliary_geometry(3)
      TYPE(transition_augmentation_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: augmentation_integrals
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: projection_cache
      TYPE(lattice_overlap_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: cached_fields

      COMPLEX(dp), ALLOCATABLE :: bare_left_gradient(:, :, :), bare_right_gradient(:, :, :), &
         cl(:, :), cr(:, :), delta(:, :), dl(:, :), dr(:, :), gcl(:, :), gcr(:, :), gdl(:, :), &
         gdr(:, :), gl(:, :), gr(:, :), lattice_gr(:, :, :), q(:, :), unused_c(:, :), &
         unused_d(:, :), unused_w(:, :), wl(:, :), work(:, :), wr(:, :)
      COMPLEX(dp), ALLOCATABLE, TARGET                   :: lattice_gl(:, :, :)
      COMPLEX(dp), POINTER :: left_geometry_coefficients(:, :, :)
      INTEGER                                            :: atom, aux, axis, cache_row, cache_rows, &
                                                            first, ia, image, ir, kind, last, &
                                                            left_image, nang, nl, np, nr, &
                                                            right_image, zero(3, 1)
      INTEGER(int_8)                                     :: field_words
      LOGICAL :: cache_ready, cached_potentials, combined_field_adjoint, geometry, left_term, &
         left_zero, q_geometry, right_term, right_zero, same_ao_block, store_fields, zero_potential
      REAL(dp)                                           :: local_cell(3, 3), position(3), &
                                                            potential_geometry(3), radius, &
                                                            sphere_geometry(3)
      REAL(dp), ALLOCATABLE :: local_atoms(:, :), local_points(:, :), point_geometry(:, :), &
         points(:, :), potential_covector(:), potential_gradient(:, :, :), potentials(:, :), &
         unused_points(:, :), weighted_potential(:), weights(:)
      TYPE(inverse_field_workspace_type)                 :: left_fields, right_fields
      TYPE(transition_augmentation_type), POINTER        :: qi
      TYPE(transition_augmentation_type), TARGET         :: temporary_augmentation

      IF (frame%atom_local) THEN
         CPASSERT(PRESENT(atom_geometry) .AND. PRESENT(projection_cache))
         CPASSERT(.NOT. PRESENT(left_coefficients_covector))
         CPASSERT(.NOT. PRESENT(right_coefficients_covector))
      ELSE
         CPASSERT(.NOT. frame%direct)
         CPASSERT(PRESENT(coefficient_images) .AND. PRESENT(coupled_coefficients))
         CPASSERT(PRESENT(left_coefficients_covector))
         CPASSERT(PRESENT(right_coefficients_covector))
      END IF
      CPASSERT(center >= 1 .AND. center <= SIZE(frame%center_atoms))
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      CPASSERT(ALL(center_image*frame%periodicity == center_image))
      atom = frame%center_atoms(center)
      kind = frame%center_kinds(center)
      first = frame%projector_first(center)
      last = frame%projector_last(center)
      np = last - first + 1
      nl = left_range(2) - left_range(1) + 1
      nr = right_range(2) - right_range(1) + 1
      nang = SIZE(angular_weights)
      CPASSERT(nl > 0 .AND. nr > 0 .AND. nang > 0 .AND. fields%nfunction > 0)
      CPASSERT(left_range(1) >= 1 .AND. left_range(2) <= SIZE(frame%coefficients, 2))
      CPASSERT(right_range(1) >= 1 .AND. right_range(2) <= SIZE(frame%coefficients, 2))
      CPASSERT(ALL(SHAPE(covector) == [nl, nr, fields%nfunction]))
      IF (.NOT. frame%atom_local) THEN
      IF (ANY(SHAPE(left_coefficients_covector) /= [SIZE(coupled_coefficients, 1), nl, SIZE(coefficient_images, 2)])) THEN
         CPABORT("Invalid left coupled coefficient covector dimensions")
      END IF
      IF (ANY(SHAPE(right_coefficients_covector) /= [SIZE(coupled_coefficients, 1), nr, SIZE(coefficient_images, 2)])) THEN
         CPABORT("Invalid right coupled coefficient covector dimensions")
      END IF
      END IF
      CPASSERT(augmentation%nproj == 0 .OR. augmentation%nproj == np)
      CPASSERT(SIZE(r) >= 3 .AND. SIZE(radial_weights) == SIZE(r))
      CPASSERT(ALL(r >= 0.0_dp) .AND. ALL(r(2:) > r(:SIZE(r) - 1)))
      CPASSERT(ALL(SHAPE(directions) == [3, nang]))
      CPASSERT(ABS(SUM(angular_weights) - fourpi) <= 1.0e-10_dp)
      CPASSERT(MAXVAL(ABS(SUM(directions**2, DIM=1) - 1.0_dp)) <= 1.0e-12_dp)
      same_ao_block = ALL(left_range == right_range) .AND. ALL(ao_image == 0)
      geometry = PRESENT(atom_geometry) .OR. PRESENT(cell_geometry) .OR. PRESENT(auxiliary_geometry)
      combined_field_adjoint = geometry .AND. same_ao_block .AND. combine_identical_blocks
      IF (geometry) THEN
         IF (.NOT. (PRESENT(atom_geometry) .AND. PRESENT(cell_geometry) .AND. PRESENT(auxiliary_geometry))) THEN
            CPABORT("All coupled center geometry outputs are required")
         END IF
         IF (ANY(SHAPE(atom_geometry) /= SHAPE(frame%positions))) THEN
            CPABORT("Invalid coupled center geometry dimensions")
         END IF
         atom_geometry = 0.0_dp
         cell_geometry = 0.0_dp
         auxiliary_geometry = 0.0_dp
         ALLOCATE (local_atoms(3, SIZE(frame%positions, 2)), point_geometry(3, nang))
      END IF
      ALLOCATE (wl(np, nl), wr(np, nr), gl(np, nl), gr(np, nr))
      CALL lattice_coefficients(frame, center, left_range, -center_image, wl, &
                                coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                projection_cache=projection_cache)
      CALL lattice_coefficients(frame, center, right_range, ao_image - center_image, wr, &
                                coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                projection_cache=projection_cache)
      IF (PRESENT(left_coefficients_covector)) left_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(right_coefficients_covector)) right_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      gl = CMPLX(0.0_dp, 0.0_dp, dp)
      gr = CMPLX(0.0_dp, 0.0_dp, dp)
      position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(center_image, dp))
      radius = frame%delta_cache(kind)%radius
      CPASSERT(r(SIZE(r)) >= radius)
      left_term = .TRUE.
      right_term = .TRUE.
      IF (.NOT. frame%atom_local) THEN
         left_image = 0
         right_image = 0
         DO image = 1, SIZE(coefficient_images, 2)
            IF (ALL(coefficient_images(:, image) == -center_image)) left_image = image
            IF (ALL(coefficient_images(:, image) == ao_image - center_image)) right_image = image
         END DO
         ! Each complete field multiplies the opposite center-local difference.
         ! Missing translations are fixed zeros. A stored zero still has a derivative.
         left_term = right_image > 0
         right_term = left_image > 0
         IF (.NOT. (left_term .OR. right_term)) RETURN
      END IF
      left_zero = ALL(wl == CMPLX(0.0_dp, 0.0_dp, dp))
      right_zero = ALL(wr == CMPLX(0.0_dp, 0.0_dp, dp))
      ! Both first derivatives of the quadratic DIRECT correction vanish at zero overlap.
      IF (frame%direct .AND. left_zero .AND. right_zero) RETURN
      qi => temporary_augmentation
      IF (PRESENT(augmentation_integrals)) qi => augmentation_integrals
      IF (radius > 0.0_dp) THEN
         CALL prepare_transition_potentials(qi, fields, r, radial_weights, directions, position, auxiliary_center, &
                                            radius, frame%cell, gradients=geometry)
         cached_potentials = ALLOCATED(qi%potential_fields)
         IF (cached_potentials .AND. geometry) cached_potentials = ALLOCATED(qi%potential_fields%gradient)
         ALLOCATE (points(3, nang), local_points(3, nang), potentials(nang, fields%nfunction), &
                   weights(nang), weighted_potential(nang), delta(nang, np), work(nang, nr), &
                   cl(nang, nl), dl(nang, nl), cr(nang, nr), dr(nang, nr), &
                   gcl(nang, nl), gdl(nang, nl), gcr(nang, nr), gdr(nang, nr))
         NULLIFY (left_geometry_coefficients)
         IF (geometry) THEN
            ! Both inverse representations reuse the Gaussian gradient in the reverse pass.
            IF (left_term) ALLOCATE (bare_left_gradient(nang, nl, 3))
            IF (right_term .AND. .NOT. same_ao_block) ALLOCATE (bare_right_gradient(nang, nr, 3))
         END IF
         IF (.NOT. frame%atom_local) THEN
            ALLOCATE (lattice_gl(SIZE(coupled_coefficients, 1), nl, SIZE(coefficient_images, 2)), &
                      lattice_gr(SIZE(coupled_coefficients, 1), nr, SIZE(coefficient_images, 2)))
            IF (geometry) THEN
               IF (.NOT. same_ao_block .OR. combined_field_adjoint) left_geometry_coefficients => lattice_gl
            END IF
         END IF
         IF (geometry) ALLOCATE (potential_gradient(3, fields%nfunction, nang), potential_covector(nang))
         cache_ready = .FALSE.
         store_fields = .FALSE.
         IF (PRESENT(cached_fields)) THEN
            CPASSERT(geometry)
            cache_ready = ALLOCATED(cached_fields%cl)
            IF (.NOT. cache_ready .AND. ASSOCIATED(cached_fields%field_budget)) THEN
               cache_rows = COUNT(r < radius .AND. radial_weights /= 0.0_dp)
               field_words = 2_int_8*INT(nang, int_8)*INT(cache_rows, int_8)* &
                             (INT(np, int_8) + 4_int_8*(INT(nl, int_8) + INT(nr, int_8)))
               IF (field_words <= INT(cached_fields%field_budget, int_8)) THEN
                  ALLOCATE (cached_fields%delta(nang, np, cache_rows), &
                            cached_fields%cl(nang, nl, cache_rows), cached_fields%cr(nang, nr, cache_rows), &
                            cached_fields%gradient_left(nang, nl, 3, cache_rows), &
                            cached_fields%gradient_right(nang, nr, 3, cache_rows), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
                  cached_fields%field_budget = cached_fields%field_budget - INT(field_words)
                  store_fields = .TRUE.
               END IF
            END IF
         END IF
         zero = 0
         cache_row = 0
         DO ir = 1, SIZE(r)
            IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
            cache_row = cache_row + 1
            local_points(:, :) = r(ir)*directions
            DO ia = 1, nang
               points(:, ia) = position + local_points(:, ia)
            END DO
            IF (cached_potentials) THEN
               DO ia = 1, nang
                  CALL transition_potential_point(qi%potential_fields, ia, cache_row, potentials(ia, :))
                  IF (geometry) potential_gradient(:, :, ia) = qi%potential_fields%gradient(:, :, ia, cache_row)
               END DO
            ELSE IF (geometry) THEN
               CALL gaussian_coulomb_fields_evaluate_batch(fields, points - SPREAD(auxiliary_center, 2, nang), &
                                                           potentials, potential_gradient)
            ELSE
               CALL gaussian_coulomb_fields_evaluate_batch(fields, points - SPREAD(auxiliary_center, 2, nang), potentials)
            END IF
            ! Fill every cache row even when this auxiliary shell has an exact zero.
            ! A later RI shell can be nonzero at the same orbital quadrature points.
            zero_potential = ALL(potentials == 0.0_dp)
            IF (geometry .AND. zero_potential) zero_potential = ALL(potential_gradient == 0.0_dp)
            IF (zero_potential .AND. .NOT. store_fields) CYCLE
            IF (cache_ready) THEN
               delta(:, :) = cached_fields%delta(:, :, cache_row)
               cl(:, :) = cached_fields%cl(:, :, cache_row)
               cr(:, :) = cached_fields%cr(:, :, cache_row)
               dl(:, :) = -MATMUL(delta, wl)
               dr(:, :) = -MATMUL(delta, wr)
               IF (ALLOCATED(bare_left_gradient)) bare_left_gradient(:, :, :) = cached_fields%gradient_left(:, :, :, cache_row)
               IF (ALLOCATED(bare_right_gradient)) THEN
                  bare_right_gradient(:, :, :) = cached_fields%gradient_right(:, :, :, cache_row)
               END IF
            ELSE
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), local_points, &
                                               [0.0_dp, 0.0_dp, 0.0_dp], frame%cell, zero, &
                                               [0.0_dp, 0.0_dp, 0.0_dp], delta)
               IF (left_term) THEN
                  CALL lattice_residual_fields(frame, left_range, [0, 0, 0], points, delta, wl, cl, dl, left_fields, &
                                               unused_c, unused_d, unused_w, point_response=unused_points, derivatives=.FALSE., &
                                               coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                               bare_gradient=bare_left_gradient)
               ELSE
                  dl(:, :) = -MATMUL(delta, wl)
               END IF
               IF (same_ao_block) THEN
                  cr(:, :) = cl
                  dr(:, :) = dl
               ELSE IF (right_term) THEN
                  CALL lattice_residual_fields(frame, right_range, ao_image, points, delta, wr, cr, dr, right_fields, &
                                               unused_c, unused_d, unused_w, point_response=unused_points, derivatives=.FALSE., &
                                               coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                               bare_gradient=bare_right_gradient)
               ELSE
                  dr(:, :) = -MATMUL(delta, wr)
               END IF
               IF (store_fields) THEN
                  cached_fields%delta(:, :, cache_row) = delta
                  IF (left_term) cached_fields%cl(:, :, cache_row) = cl
                  IF (right_term) cached_fields%cr(:, :, cache_row) = cr
                  IF (ALLOCATED(bare_left_gradient)) THEN
                     cached_fields%gradient_left(:, :, :, cache_row) = bare_left_gradient
                  END IF
                  IF (ALLOCATED(bare_right_gradient)) THEN
                     cached_fields%gradient_right(:, :, :, cache_row) = bare_right_gradient
                  END IF
               END IF
            END IF
            IF (zero_potential) CYCLE
            weights(:) = 0.5_dp*radial_weights(ir)*angular_weights
            gcl = CMPLX(0.0_dp, 0.0_dp, dp)
            gdl = CMPLX(0.0_dp, 0.0_dp, dp)
            gcr = CMPLX(0.0_dp, 0.0_dp, dp)
            gdr = CMPLX(0.0_dp, 0.0_dp, dp)
            potential_geometry = 0.0_dp
            DO aux = 1, fields%nfunction
               weighted_potential(:) = weights*potentials(:, aux)
               IF (geometry) potential_covector = 0.0_dp
               IF (left_term) THEN
                  DO ia = 1, nang
                     work(ia, :) = weighted_potential(ia)*dr(ia, :)
                  END DO
                  CALL field_product(work, covector(:, :, aux), gcl, .TRUE., .FALSE., .TRUE.)
                  CALL field_product(cl, covector(:, :, aux), work, .FALSE., .FALSE., .FALSE.)
                  IF (geometry) potential_covector(:) = weights*REAL(SUM(CONJG(work)*dr, DIM=2), dp)
                  DO ia = 1, nang
                     gdr(ia, :) = gdr(ia, :) + weighted_potential(ia)*work(ia, :)
                  END DO
               END IF
               IF (right_term) THEN
                  DO ia = 1, nang
                     work(ia, :) = weighted_potential(ia)*cr(ia, :)
                  END DO
                  CALL field_product(work, covector(:, :, aux), gdl, .TRUE., .FALSE., .TRUE.)
                  CALL field_product(dl, covector(:, :, aux), work, .FALSE., .FALSE., .FALSE.)
                  IF (geometry) potential_covector(:) = potential_covector + weights*REAL(SUM(CONJG(work)*cr, DIM=2), dp)
                  DO ia = 1, nang
                     gcr(ia, :) = gcr(ia, :) + weighted_potential(ia)*work(ia, :)
                  END DO
               END IF
               IF (geometry) THEN
                  DO ia = 1, nang
                     potential_geometry = potential_geometry + potential_covector(ia)*potential_gradient(:, aux, ia)
                  END DO
               END IF
            END DO
            IF (right_term) CALL field_product(delta, gdl, gl, .TRUE., .TRUE., .FALSE., -1.0_dp)
            IF (left_term) CALL field_product(delta, gdr, gr, .TRUE., .TRUE., .FALSE., -1.0_dp)
            IF (frame%atom_local) THEN
               CALL field_product(delta, gcl, gl, .TRUE., .TRUE., .FALSE., -1.0_dp)
               CALL field_product(delta, gcr, gr, .TRUE., .TRUE., .FALSE., -1.0_dp)
            ELSE IF (.NOT. geometry .OR. (same_ao_block .AND. .NOT. combined_field_adjoint)) THEN
               ! Keep the two coefficient covectors separate when requested by the caller.
               IF (left_term) THEN
                  CALL qs_upf_inverse_lattice_field_adjoint(frame, points, [0, 0, 0], coefficient_images, gcl, lattice_gl)
                  left_coefficients_covector(:, :, :) = left_coefficients_covector + lattice_gl
               END IF
               IF (right_term) THEN
                  CALL qs_upf_inverse_lattice_field_adjoint(frame, points, ao_image, coefficient_images, gcr, lattice_gr)
                  right_coefficients_covector(:, :, :) = right_coefficients_covector + lattice_gr
               END IF
            END IF
            IF (geometry) THEN
               ! At the same AO block and image, both covectors act on the same geometry map.
               IF (same_ao_block) gcl(:, :) = gcl + gcr
               sphere_geometry = 0.0_dp
               IF (left_term) THEN
                  IF (frame%atom_local) THEN
                     CALL qs_upf_inverse_lattice_gaussian_adjoint(frame, points, [0, 0, 0], left_range, gcl, &
                                                                  point_geometry, local_atoms, local_cell, 2.0_dp, &
                                                                  workspace=left_fields%gaussian, &
                                                                  bare_gradient=bare_left_gradient)
                  ELSE
                     CALL qs_upf_inverse_lattice_geometry_adjoint(frame, points, [0, 0, 0], coefficient_images, &
                                                                  coupled_coefficients(:, left_range(1):left_range(2), :), &
                                                                 left_range, gcl, point_geometry, local_atoms, local_cell, 2.0_dp, &
                                                                 workspace=left_fields%gaussian, bare_gradient=bare_left_gradient, &
                                                                  coefficients_covector=left_geometry_coefficients)
                     IF (ASSOCIATED(left_geometry_coefficients)) THEN
                        left_coefficients_covector(:, :, :) = left_coefficients_covector + lattice_gl
                     END IF
                  END IF
                  atom_geometry(:, :) = atom_geometry + local_atoms
                  cell_geometry(:, :) = cell_geometry + local_cell
                  sphere_geometry = SUM(point_geometry, DIM=2)
               END IF
               IF (right_term .AND. .NOT. same_ao_block) THEN
                  IF (frame%atom_local) THEN
                     CALL qs_upf_inverse_lattice_gaussian_adjoint(frame, points, ao_image, right_range, gcr, &
                                                                  point_geometry, local_atoms, local_cell, 2.0_dp, &
                                                                  workspace=right_fields%gaussian, &
                                                                  bare_gradient=bare_right_gradient)
                  ELSE
                     CALL qs_upf_inverse_lattice_geometry_adjoint(frame, points, ao_image, coefficient_images, &
                                                                  coupled_coefficients(:, right_range(1):right_range(2), :), &
                                                                  right_range, gcr, point_geometry, local_atoms, local_cell, &
                                                                  2.0_dp, workspace=right_fields%gaussian, &
                                                                  bare_gradient=bare_right_gradient, &
                                                                  coefficients_covector=lattice_gr)
                     right_coefficients_covector(:, :, :) = right_coefficients_covector + lattice_gr
                  END IF
                  atom_geometry(:, :) = atom_geometry + local_atoms
                  cell_geometry(:, :) = cell_geometry + local_cell
                  sphere_geometry = sphere_geometry + SUM(point_geometry, DIM=2)
               END IF
               ! The own-center difference field and radial/angular measure are rigid on this
               ! moving sphere. All other field centers retain their actual physical images.
               sphere_geometry = sphere_geometry + potential_geometry
               atom_geometry(:, atom) = atom_geometry(:, atom) + sphere_geometry
               DO axis = 1, 3
                  cell_geometry(:, axis) = cell_geometry(:, axis) + sphere_geometry*REAL(center_image(axis), dp)
               END DO
               auxiliary_geometry = auxiliary_geometry - potential_geometry
            END IF
         END DO
      END IF
      IF (augmentation%nproj > 0 .AND. .NOT. (left_zero .AND. right_zero)) THEN
         ! The Q derivative multiplies both overlaps. Each overlap derivative needs only the other overlap.
         q_geometry = geometry .AND. .NOT. (left_zero .OR. right_zero)
         ALLOCATE (q(np, np))
         CALL prepare_transition_augmentation(fields, augmentation, position - auxiliary_center, &
                                              directions, angular_weights, qi, q_geometry, frame%cell)
         potential_geometry = 0.0_dp
         DO aux = 1, fields%nfunction
            q(:, :) = CMPLX(qi%values(:, :, aux), 0.0_dp, dp)
            IF (.NOT. right_zero) gl(:, :) = gl + MATMUL(MATMUL(q, wr), CONJG(TRANSPOSE(covector(:, :, aux))))
            IF (.NOT. left_zero) gr(:, :) = gr + MATMUL(MATMUL(CONJG(TRANSPOSE(q)), wl), covector(:, :, aux))
            IF (q_geometry) THEN
               DO axis = 1, 3
                  q(:, :) = CMPLX(qi%gradient(:, :, aux, axis), 0.0_dp, dp)
                  potential_geometry(axis) = potential_geometry(axis) + &
                                             REAL(SUM(CONJG(covector(:, :, aux))*MATMUL(MATMUL(CONJG(TRANSPOSE(wl)), q), wr)), dp)
               END DO
            END IF
         END DO
         IF (q_geometry) THEN
            atom_geometry(:, atom) = atom_geometry(:, atom) + potential_geometry
            DO axis = 1, 3
               cell_geometry(:, axis) = cell_geometry(:, axis) + potential_geometry*REAL(center_image(axis), dp)
            END DO
            auxiliary_geometry = auxiliary_geometry - potential_geometry
         END IF
      END IF
      IF (frame%atom_local) THEN
         CALL lattice_projection_adjoint(frame, center, left_range, -center_image, gl, &
                                         atom_geometry, cell_geometry, projection_cache)
         CALL lattice_projection_adjoint(frame, center, right_range, ao_image - center_image, gr, &
                                         atom_geometry, cell_geometry, projection_cache)
      ELSE
         IF (left_image > 0) THEN
            left_coefficients_covector(first:last, :, left_image) = left_coefficients_covector(first:last, :, left_image) + gl
         END IF
         IF (right_image > 0) THEN
            right_coefficients_covector(first:last, :, right_image) = right_coefficients_covector(first:last, :, right_image) + gr
         END IF
      END IF
   END SUBROUTINE lattice_center_adjoint_validated

! **************************************************************************************************
!> \brief Evaluate one lattice center with reusable relative-image projector overlaps.
!>        The public caller validates the shared coefficient domain. The private workspace
!>        belongs to one AO block pair, physical image and geometry call.
!> \param frame ...
!> \param center ...
!> \param left_range ...
!> \param right_range ...
!> \param ao_image ...
!> \param center_image ...
!> \param fields ...
!> \param auxiliary_center ...
!> \param augmentation ...
!> \param r ...
!> \param radial_weights ...
!> \param directions ...
!> \param angular_weights ...
!> \param integral ...
!> \param response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param auxiliary_response ...
!> \param overlaps ...
!> \param coefficient_images ...
!> \param coupled_coefficients ...
!> \param coupled_response ...
!> \param augmentation_integrals ...
!> \param moment_cache Optional assembly-local moments with fixed inverse coefficients and geometry.
!> \param moment_key Auxiliary atom, relative image and native shell for the moment cache.
!> \param difference_cache Assembly-local own-center fields, sharing the existing payload budget.
! **************************************************************************************************
   SUBROUTINE lattice_center_with_overlaps(frame, center, left_range, right_range, ao_image, center_image, &
                                           fields, auxiliary_center, augmentation, r, radial_weights, &
                                           directions, angular_weights, integral, response, atom_response, &
                                           cell_response, auxiliary_response, overlaps, &
                                           coefficient_images, coupled_coefficients, coupled_response, augmentation_integrals, &
                                           moment_cache, moment_key, difference_cache)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2), &
                                                            ao_image(3), center_image(3)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      COMPLEX(dp), INTENT(OUT)                           :: integral(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            auxiliary_response(3)
      TYPE(lattice_overlap_type), INTENT(INOUT)          :: overlaps
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      TYPE(transition_augmentation_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: augmentation_integrals
      TYPE(lattice_moment_cache_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: moment_cache
      INTEGER, INTENT(IN), OPTIONAL                      :: moment_key(5)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: difference_cache

      COMPLEX(dp), ALLOCATABLE :: cl(:, :), cr(:, :), delta(:, :), dl(:, :), dq(:, :), dr(:, :), &
         dwl(:, :), dwr(:, :), fcl(:, :), fcr(:, :), fdl(:, :), fdr(:, :), moment_left(:, :, :), &
         moment_right(:, :, :), moments_work(:, :), q(:, :), response_left(:, :, :), &
         response_right(:, :, :), weighted_fields(:, :), wl(:, :), work(:, :), wr(:, :)
      INTEGER                                            :: atom, aux, cache_row, cache_rows, ia, &
                                                            ir, j, kind, nang, nl, np, nr, &
                                                            zero(3, 1)
      INTEGER(int_8)                                     :: batch_words, field_words
      INTEGER, TARGET                                    :: temporary_potential_words
      LOGICAL :: batch_moments, cache_fields, cache_ready, cached_potentials, derivatives, &
         factored, left_compute, left_needed, left_zero, right_compute, right_needed, right_zero, &
         valid_moment
      REAL(dp)                                           :: dposition(3), position(3), radius, scale
      REAL(dp), ALLOCATABLE :: dpoints(:, :), local_points(:, :), points(:, :), &
         potential_gradient(:, :, :), potentials(:, :), weighted_potential(:), weights(:)
      TYPE(inverse_field_workspace_type)                 :: left_fields, right_fields
      TYPE(linear_moment_type), POINTER                  :: left_integrals, right_integrals
      TYPE(radial_difference_fields_type), POINTER       :: own_fields
      TYPE(transition_augmentation_type), POINTER        :: potential_cache, qi
      TYPE(transition_augmentation_type), TARGET         :: temporary_augmentation

      CPASSERT(center >= 1 .AND. center <= SIZE(frame%center_atoms))
      CPASSERT(ALL(ao_image*frame%periodicity == ao_image))
      CPASSERT(ALL(center_image*frame%periodicity == center_image))
      atom = frame%center_atoms(center)
      kind = frame%center_kinds(center)
      np = frame%projector_last(center) - frame%projector_first(center) + 1
      nl = left_range(2) - left_range(1) + 1
      nr = right_range(2) - right_range(1) + 1
      nang = SIZE(angular_weights)
      CPASSERT(nl > 0 .AND. nr > 0 .AND. nang > 0 .AND. fields%nfunction > 0)
      CPASSERT(left_range(1) >= 1 .AND. left_range(2) <= SIZE(frame%coefficients, 2))
      CPASSERT(right_range(1) >= 1 .AND. right_range(2) <= SIZE(frame%coefficients, 2))
      CPASSERT(ALL(SHAPE(integral) == [nl, nr, fields%nfunction]))
      CPASSERT(augmentation%nproj == 0 .OR. augmentation%nproj == np)
      CPASSERT(SIZE(r) >= 3 .AND. SIZE(radial_weights) == SIZE(r))
      CPASSERT(ALL(r >= 0.0_dp) .AND. ALL(r(2:) > r(:SIZE(r) - 1)))
      CPASSERT(ALL(SHAPE(directions) == [3, nang]))
      CPASSERT(ABS(SUM(angular_weights) - fourpi) <= 1.0e-10_dp)
      CPASSERT(MAXVAL(ABS(SUM(directions**2, DIM=1) - 1.0_dp)) <= 1.0e-12_dp)
      derivatives = PRESENT(response)
      dposition = 0.0_dp
      position = frame%positions(:, atom) + MATMUL(frame%cell, REAL(center_image, dp))
      IF (derivatives) THEN
         CPASSERT(ALL(SHAPE(response) == SHAPE(integral)))
         IF (.NOT. (PRESENT(atom_response) .AND. PRESENT(cell_response) .AND. PRESENT(auxiliary_response))) THEN
            CPABORT("All lattice geometry responses are required")
         END IF
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         dposition = atom_response(:, atom) + MATMUL(cell_response, REAL(center_image, dp))
         response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (.NOT. ALLOCATED(overlaps%left)) THEN
         ALLOCATE (overlaps%left(np, nl), overlaps%right(np, nr))
         IF (derivatives) THEN
            ALLOCATE (overlaps%dleft(np, nl), overlaps%dright(np, nr))
            CALL lattice_coefficients(frame, center, left_range, -center_image, &
                                      overlaps%left, overlaps%dleft, atom_response, cell_response, &
                                      coefficient_images, coupled_coefficients, coupled_response, difference_cache)
            CALL lattice_coefficients(frame, center, right_range, ao_image - center_image, &
                                      overlaps%right, overlaps%dright, atom_response, cell_response, &
                                      coefficient_images, coupled_coefficients, coupled_response, difference_cache)
         ELSE
            CALL lattice_coefficients(frame, center, left_range, -center_image, overlaps%left, &
                                      coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                      projection_cache=difference_cache)
            CALL lattice_coefficients(frame, center, right_range, ao_image - center_image, overlaps%right, &
                                      coefficient_images=coefficient_images, coupled_coefficients=coupled_coefficients, &
                                      projection_cache=difference_cache)
         END IF
      END IF
      CPASSERT(ALL(SHAPE(overlaps%left) == [np, nl]))
      CPASSERT(ALL(SHAPE(overlaps%right) == [np, nr]))
      ALLOCATE (wl(np, nl), wr(np, nr))
      wl(:, :) = overlaps%left
      wr(:, :) = overlaps%right
      IF (derivatives) THEN
         CPASSERT(ALLOCATED(overlaps%dleft) .AND. ALLOCATED(overlaps%dright))
         ALLOCATE (dwl(np, nl), dwr(np, nr))
         dwl(:, :) = overlaps%dleft
         dwr(:, :) = overlaps%dright
      END IF
      integral = CMPLX(0.0_dp, 0.0_dp, dp)
      radius = frame%delta_cache(kind)%radius
      CPASSERT(r(SIZE(r)) >= radius)
      ! A zero correction can have a nonzero response through its coefficients.
      ! Skip the radial integrals only when that response is zero as well.
      left_zero = ALL(wl == CMPLX(0.0_dp, 0.0_dp, dp))
      right_zero = ALL(wr == CMPLX(0.0_dp, 0.0_dp, dp))
      IF (left_zero .AND. right_zero) THEN
         IF (.NOT. derivatives) RETURN
         IF (ALL(dwl == CMPLX(0.0_dp, 0.0_dp, dp)) .AND. ALL(dwr == CMPLX(0.0_dp, 0.0_dp, dp))) RETURN
      END IF
      ! Each linear moment multiplies the opposite projector coefficient. A vanished
      ! coefficient still needs that moment when its geometry response is nonzero.
      left_needed = .NOT. right_zero
      right_needed = .NOT. left_zero
      IF (derivatives) THEN
         left_needed = left_needed .OR. ANY(dwr /= CMPLX(0.0_dp, 0.0_dp, dp))
         right_needed = right_needed .OR. ANY(dwl /= CMPLX(0.0_dp, 0.0_dp, dp))
      END IF
      qi => temporary_augmentation
      IF (PRESENT(augmentation_integrals)) qi => augmentation_integrals
      potential_cache => qi
      IF (.NOT. frame%direct .AND. radius > 0.0_dp) THEN
         ALLOCATE (moment_left(np, nl, fields%nfunction), moment_right(np, nr, fields%nfunction))
         moment_left = CMPLX(0.0_dp, 0.0_dp, dp)
         moment_right = CMPLX(0.0_dp, 0.0_dp, dp)
         left_compute = left_needed
         right_compute = right_needed
         NULLIFY (left_integrals, right_integrals)
         IF (.NOT. derivatives .AND. PRESENT(moment_cache)) THEN
            CPASSERT(PRESENT(moment_key))
            ! Reserve half the moment payload for local Delta*V*Delta integrals, which
            ! are shared by all Gaussian blocks and translations. Existing entries remain usable.
            IF (left_needed) THEN
               CALL lattice_moment_entry(moment_cache, [center, left_range, -center_image, moment_key], &
                                         np, nl, fields%nfunction, left_integrals, &
                                         reserved_words=MERGE(max_cached_potential_words/4, 0, frame%atom_local))
               IF (ASSOCIATED(left_integrals)) THEN
                  IF (ALLOCATED(left_integrals%values)) THEN
                     moment_left(:, :, :) = left_integrals%values
                     left_compute = .FALSE.
                  END IF
               END IF
            END IF
            IF (right_needed) THEN
               CALL lattice_moment_entry(moment_cache, [center, right_range, ao_image - center_image, moment_key], &
                                         np, nr, fields%nfunction, right_integrals, &
                                         reserved_words=MERGE(max_cached_potential_words/4, 0, frame%atom_local))
               IF (ASSOCIATED(right_integrals)) THEN
                  IF (ALLOCATED(right_integrals%values)) THEN
                     moment_right(:, :, :) = right_integrals%values
                     right_compute = .FALSE.
                  END IF
               END IF
            END IF
         END IF
         factored = .FALSE.
         IF (left_compute .OR. right_compute) THEN
            NULLIFY (own_fields)
            IF (PRESENT(difference_cache)) THEN
               CALL lattice_difference_fields(frame, kind, r, radial_weights, directions, difference_cache, own_fields)
            END IF
            CALL prepare_transition_potentials(qi, fields, r, radial_weights, directions, position, auxiliary_center, &
                                               radius, frame%cell, gradients=derivatives)
            IF (.NOT. derivatives .AND. left_compute .AND. right_compute .AND. PRESENT(moment_cache) .AND. &
                .NOT. ALLOCATED(qi%potential_fields)) THEN
               ! Both moments use the same auxiliary field even if the assembly cache is full.
               temporary_potential_words = max_cached_lattice_field_words/8
               temporary_augmentation%potential_budget => temporary_potential_words
               potential_cache => temporary_augmentation
               CALL prepare_transition_potentials(potential_cache, fields, r, radial_weights, directions, position, &
                                                  auxiliary_center, radius, frame%cell, gradients=.FALSE.)
            END IF
            ! A value-only zero auxiliary field contributes no linear moment. The original
            ! Q or PAW transition term below is integrated separately and remains required.
            IF (.NOT. derivatives .AND. ALLOCATED(potential_cache%potential_fields)) THEN
               factored = potential_cache%potential_fields%zero_values
            END IF
            IF (.NOT. factored .AND. .NOT. derivatives .AND. PRESENT(moment_cache)) THEN
               factored = .TRUE.
               IF (left_compute) THEN
                  CALL lattice_factored_moment(frame, center, center_image, left_range, [0, 0, 0], fields, &
                                               auxiliary_center, r, radial_weights, directions, angular_weights, &
                                               coefficient_images, coupled_coefficients, own_fields, potential_cache, &
                                               moment_cache, moment_key, left_fields, overlaps%gaussian_left, &
                                               overlaps%field_budget, moment_left, valid_moment, overlaps%support_left, &
                                               local_coefficients=wl)
                  factored = factored .AND. valid_moment
               END IF
               IF (right_compute) THEN
                  CALL lattice_factored_moment(frame, center, center_image, right_range, ao_image, fields, &
                                               auxiliary_center, r, radial_weights, directions, angular_weights, &
                                               coefficient_images, coupled_coefficients, own_fields, potential_cache, &
                                               moment_cache, moment_key, right_fields, overlaps%gaussian_right, &
                                               overlaps%field_budget, moment_right, valid_moment, overlaps%support_right, &
                                               local_coefficients=wr)
                  factored = factored .AND. valid_moment
               END IF
            END IF
         END IF
         IF ((left_compute .OR. right_compute) .AND. .NOT. factored) THEN
            IF (left_compute) moment_left = CMPLX(0.0_dp, 0.0_dp, dp)
            IF (right_compute) moment_right = CMPLX(0.0_dp, 0.0_dp, dp)
            cached_potentials = ALLOCATED(potential_cache%potential_fields)
            IF (cached_potentials .AND. derivatives) cached_potentials = ALLOCATED(potential_cache%potential_fields%gradient)
            ! The quadrature and orbital fields are fixed for this AO pair and physical center image.
            ! Auxiliary shells change only their potential. Bound the shared per-pair cache in DP words.
            cache_rows = COUNT(r < radius .AND. radial_weights /= 0.0_dp)
            cache_ready = ALLOCATED(overlaps%cl)
            cache_fields = cache_ready
            IF (.NOT. cache_fields .AND. ASSOCIATED(overlaps%field_budget)) THEN
               ! The own-center difference field is rigid in these moving integration coordinates.
               field_words = 2_int_8*INT(nang, int_8)*(INT(nl, int_8) + INT(nr, int_8))*INT(cache_rows, int_8)
               IF (derivatives) field_words = 2_int_8*field_words
               field_words = field_words + 2_int_8*INT(nang, int_8)*INT(np, int_8)*INT(cache_rows, int_8)
               IF (field_words <= INT(overlaps%field_budget, int_8)) THEN
                  ALLOCATE (overlaps%cl(nang, nl, cache_rows), overlaps%cr(nang, nr, cache_rows), &
                            overlaps%delta(nang, np, cache_rows))
                  IF (derivatives) THEN
                     ALLOCATE (overlaps%fcl(nang, nl, cache_rows), overlaps%fcr(nang, nr, cache_rows))
                  END IF
                  overlaps%field_budget = overlaps%field_budget - INT(field_words)
                  cache_fields = .TRUE.
               END IF
            END IF
            IF (cache_ready) THEN
               CPASSERT(ALL(SHAPE(overlaps%cl) == [nang, nl, cache_rows]))
               CPASSERT(ALL(SHAPE(overlaps%cr) == [nang, nr, cache_rows]))
               CPASSERT(ALL(SHAPE(overlaps%delta) == [nang, np, cache_rows]))
               IF (derivatives) THEN
                  CPASSERT(ALLOCATED(overlaps%fcl))
               END IF
            END IF
            ALLOCATE (points(3, nang), local_points(3, nang), potentials(nang, fields%nfunction), &
                      weights(nang), weighted_potential(nang), delta(nang, np), work(nang, np), &
                      cl(nang, nl), dl(nang, nl), cr(nang, nr), dr(nang, nr))
            IF (derivatives) THEN
               ALLOCATE (potential_gradient(3, fields%nfunction, nang), dpoints(3, nang), &
                         fcl(nang, nl), fdl(nang, nl), fcr(nang, nr), fdr(nang, nr), &
                         response_left(np, nl, fields%nfunction), response_right(np, nr, fields%nfunction))
               response_left = CMPLX(0.0_dp, 0.0_dp, dp)
               response_right = CMPLX(0.0_dp, 0.0_dp, dp)
               DO ia = 1, nang
                  dpoints(:, ia) = dposition
               END DO
            END IF
            ! Bound additional BLAS scratch independently of the retained per-pair field cache.
            batch_words = 2_int_8*INT(np, int_8)*INT(fields%nfunction, int_8)* &
                          (INT(nang, int_8) + INT(MAX(nl, nr), int_8))
            batch_moments = .NOT. derivatives .AND. fields%nfunction > 1 .AND. np > 0 .AND. &
                            batch_words <= INT(max_cached_lattice_field_words/8, int_8)
            IF (batch_moments) THEN
               ALLOCATE (weighted_fields(nang, np*fields%nfunction), moments_work(np*fields%nfunction, MAX(nl, nr)))
            END IF
            zero = 0
            cache_row = 0
            DO ir = 1, SIZE(r)
               IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
               cache_row = cache_row + 1
               local_points(:, :) = r(ir)*directions
               DO ia = 1, nang
                  points(:, ia) = position + local_points(:, ia)
               END DO
               ! The integration coordinates move with the reconstruction center. Delta and
               ! its radial/angular measure therefore have no geometry response on this sphere.
               IF (cache_ready) THEN
                  delta(:, :) = overlaps%delta(:, :, cache_row)
                  cl(:, :) = overlaps%cl(:, :, cache_row)
                  cr(:, :) = overlaps%cr(:, :, cache_row)
                  IF (derivatives) THEN
                     fcl(:, :) = overlaps%fcl(:, :, cache_row)
                     fcr(:, :) = overlaps%fcr(:, :, cache_row)
                  END IF
               ELSE
                  IF (ASSOCIATED(own_fields)) THEN
                     delta(:, :) = own_fields%values(:, :, cache_row)
                  ELSE
                     CALL upf_radial_fields_periodic(frame%delta_cache(kind), local_points, &
                                                     [0.0_dp, 0.0_dp, 0.0_dp], frame%cell, zero, &
                                                     [0.0_dp, 0.0_dp, 0.0_dp], delta)
                  END IF
                  IF (left_needed) THEN
                     CALL lattice_residual_fields(frame, left_range, [0, 0, 0], points, delta, wl, cl, dl, &
                                                  left_fields, fcl, fdl, dwl, atom_response, cell_response, dpoints, derivatives, &
                                                  coefficient_images, coupled_coefficients, coupled_response)
                  ELSE
                     cl = CMPLX(0.0_dp, 0.0_dp, dp)
                     dl = CMPLX(0.0_dp, 0.0_dp, dp)
                     IF (derivatives) THEN
                        fcl = CMPLX(0.0_dp, 0.0_dp, dp)
                        fdl = CMPLX(0.0_dp, 0.0_dp, dp)
                     END IF
                  END IF
                  IF (right_needed) THEN
                     CALL lattice_residual_fields(frame, right_range, ao_image, points, delta, wr, cr, dr, &
                                                  right_fields, fcr, fdr, dwr, atom_response, cell_response, dpoints, derivatives, &
                                                  coefficient_images, coupled_coefficients, coupled_response)
                  ELSE
                     cr = CMPLX(0.0_dp, 0.0_dp, dp)
                     dr = CMPLX(0.0_dp, 0.0_dp, dp)
                     IF (derivatives) THEN
                        fcr = CMPLX(0.0_dp, 0.0_dp, dp)
                        fdr = CMPLX(0.0_dp, 0.0_dp, dp)
                     END IF
                  END IF
                  IF (cache_fields) THEN
                     overlaps%delta(:, :, cache_row) = delta
                     overlaps%cl(:, :, cache_row) = cl
                     overlaps%cr(:, :, cache_row) = cr
                     IF (derivatives) THEN
                        overlaps%fcl(:, :, cache_row) = fcl
                        overlaps%fcr(:, :, cache_row) = fcr
                     END IF
                  END IF
               END IF
               weights(:) = 0.5_dp*radial_weights(ir)*angular_weights
               IF (cached_potentials) THEN
                  DO ia = 1, nang
                     CALL transition_potential_point(potential_cache%potential_fields, ia, cache_row, potentials(ia, :))
                     IF (derivatives) potential_gradient(:, :, ia) = potential_cache%potential_fields%gradient(:, :, ia, cache_row)
                  END DO
               ELSE IF (derivatives) THEN
                  CALL gaussian_coulomb_fields_evaluate_batch(fields, points - SPREAD(auxiliary_center, 2, nang), &
                                                              potentials, potential_gradient)
               ELSE
                  CALL gaussian_coulomb_fields_evaluate_batch(fields, points - SPREAD(auxiliary_center, 2, nang), potentials)
               END IF
               ! Populate the shared orbital cache even when this auxiliary row vanishes.
               IF (ALL(potentials == 0.0_dp)) THEN
                  IF (.NOT. derivatives) CYCLE
                  IF (ALL(potential_gradient == 0.0_dp)) CYCLE
               END IF
               ! The local difference is -Delta W. Keep the small projector dimension
               ! through the quadrature and contract W only after the radial sum.
               IF (batch_moments) THEN
                  ! Keep the same angular sum, with all auxiliary functions in one product per side.
                  DO aux = 1, fields%nfunction
                     weighted_potential(:) = weights*potentials(:, aux)
                     DO j = 1, np
                        weighted_fields(:, j + np*(aux - 1)) = delta(:, j)*weighted_potential
                     END DO
                  END DO
                  IF (left_compute) THEN
                     CALL field_product(weighted_fields, cl, moments_work(:, :nl), .FALSE., .TRUE., .FALSE.)
                     DO aux = 1, fields%nfunction
                        j = 1 + np*(aux - 1)
                        moment_left(:, :, aux) = moment_left(:, :, aux) + moments_work(j:j + np - 1, :nl)
                     END DO
                  END IF
                  IF (right_compute) THEN
                     CALL field_product(weighted_fields, cr, moments_work(:, :nr), .FALSE., .TRUE., .FALSE.)
                     DO aux = 1, fields%nfunction
                        j = 1 + np*(aux - 1)
                        moment_right(:, :, aux) = moment_right(:, :, aux) + moments_work(j:j + np - 1, :nr)
                     END DO
                  END IF
               ELSE
                  DO aux = 1, fields%nfunction
                     weighted_potential(:) = weights*potentials(:, aux)
                     DO j = 1, np
                        work(:, j) = delta(:, j)*weighted_potential
                     END DO
                     IF (left_compute) CALL field_product(work, cl, moment_left(:, :, aux), .TRUE., .TRUE., .FALSE.)
                     IF (right_compute) CALL field_product(work, cr, moment_right(:, :, aux), .TRUE., .TRUE., .FALSE.)
                     IF (.NOT. derivatives) CYCLE
                     IF (left_compute) CALL field_product(work, fcl, response_left(:, :, aux), .TRUE., .TRUE., .FALSE.)
                     IF (right_compute) CALL field_product(work, fcr, response_right(:, :, aux), .TRUE., .TRUE., .FALSE.)
                     DO ia = 1, nang
                        scale = weights(ia)*DOT_PRODUCT(potential_gradient(:, aux, ia), dposition - auxiliary_response)
                        work(ia, :) = scale*delta(ia, :)
                     END DO
                     IF (left_compute) CALL field_product(work, cl, response_left(:, :, aux), .TRUE., .TRUE., .FALSE.)
                     IF (right_compute) CALL field_product(work, cr, response_right(:, :, aux), .TRUE., .TRUE., .FALSE.)
                  END DO
               END IF
            END DO
         END IF
         IF (ASSOCIATED(left_integrals)) THEN
            IF (left_compute .AND. .NOT. ALLOCATED(left_integrals%values)) THEN
               ALLOCATE (left_integrals%values, SOURCE=moment_left)
            END IF
         END IF
         IF (ASSOCIATED(right_integrals)) THEN
            IF (right_compute .AND. .NOT. ALLOCATED(right_integrals%values)) THEN
               ALLOCATE (right_integrals%values, SOURCE=moment_right)
            END IF
         END IF
         DO aux = 1, fields%nfunction
            CALL field_product(wl, moment_right(:, :, aux), integral(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
            CALL field_product(moment_left(:, :, aux), wr, integral(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
            IF (.NOT. derivatives) CYCLE
            CALL field_product(dwl, moment_right(:, :, aux), response(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
            CALL field_product(wl, response_right(:, :, aux), response(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
            CALL field_product(response_left(:, :, aux), wr, response(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
            CALL field_product(moment_left(:, :, aux), dwr, response(:, :, aux), .TRUE., .TRUE., .FALSE., -1.0_dp)
         END DO
      END IF
      IF (augmentation%nproj == 0) RETURN
      ! Only the quadratic augmentation vanishes when one coefficient factor is zero.
      ! A zero factor with a nonzero response must still retain its Q integral.
      IF (left_zero .OR. right_zero) THEN
         IF (.NOT. derivatives) RETURN
         IF (left_zero .AND. right_zero) RETURN
         IF (left_zero .AND. ALL(dwl == CMPLX(0.0_dp, 0.0_dp, dp))) RETURN
         IF (right_zero .AND. ALL(dwr == CMPLX(0.0_dp, 0.0_dp, dp))) RETURN
      END IF
      ALLOCATE (q(np, np))
      IF (derivatives) ALLOCATE (dq(np, np))
      CALL prepare_transition_augmentation(fields, augmentation, position - auxiliary_center, &
                                           directions, angular_weights, qi, derivatives, frame%cell)
      DO aux = 1, fields%nfunction
         q(:, :) = CMPLX(qi%values(:, :, aux), 0.0_dp, dp)
         integral(:, :, aux) = integral(:, :, aux) + MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(q, wr))
         IF (.NOT. derivatives) CYCLE
         dq = CMPLX(0.0_dp, 0.0_dp, dp)
         DO ia = 1, 3
            dq(:, :) = dq + qi%gradient(:, :, aux, ia)*(dposition(ia) - auxiliary_response(ia))
         END DO
         response(:, :, aux) = response(:, :, aux) + MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(dq, wr)) + &
                               MATMUL(CONJG(TRANSPOSE(dwl)), MATMUL(q, wr)) + &
                               MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(q, dwr))
      END DO
   END SUBROUTINE lattice_center_with_overlaps

! **************************************************************************************************
!> \brief Integrate primitive Gaussian and difference products before contracting the inverse.
!>        For m=2*chi-Delta*W, form <Delta_a|V|2*chi> and subtract each original
!>        <Delta_a|V|Delta_T>*W_Q with T=R-Q. The primitive difference integrals
!>        are independent of the selected AO columns and share the existing moment budget.
!>        All original coefficient images and interatomic products are retained.
!> \param frame Original coupled inverse frame.
!> \param center Reconstruction center defining the moving radial quadrature.
!> \param center_image Its original physical translation.
!> \param ao_range Selected original Gaussian columns.
!> \param ao_image Their original physical translation R.
!> \param fields Original auxiliary shell and fitting interaction.
!> \param auxiliary_center Original physical auxiliary center.
!> \param r Original radial nodes.
!> \param radial_weights Original radial measures including r**2.
!> \param directions Original angular nodes.
!> \param angular_weights Their original measures.
!> \param coefficient_images Original physical solution translations Q.
!> \param coefficients Full coupled W_Q in original projector and AO order.
!> \param own_fields Optional retained own-center difference values.
!> \param potentials Original auxiliary fields on these quadrature rows.
!> \param cache Existing assembly-local moment storage.
!> \param key Auxiliary atom, relative image and shell.
!> \param workspace Reusable original Gaussian scratch arrays.
!> \param gaussian_fields Twice the original Gaussian values on fixed center-image, AO-pair quadrature rows.
!> \param field_budget Existing shared payload bound for this AO pair and center-image batch.
!> \param moment Linear moment in original projector, Gaussian and auxiliary order.
!> \param valid Whether the bounded scratch allocation permits this evaluation.
!> \param support_indices Ordered coefficient images intersecting these fixed quadrature rows.
!> \param local_coefficients Hard-projector overlaps for the atom-local inverse, instead of coupled image coefficients.
! **************************************************************************************************
   SUBROUTINE lattice_factored_moment(frame, center, center_image, ao_range, ao_image, fields, auxiliary_center, &
                                      r, radial_weights, directions, angular_weights, coefficient_images, coefficients, &
                                      own_fields, potentials, cache, key, workspace, gaussian_fields, field_budget, moment, valid, &
                                      support_indices, local_coefficients)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, center_image(3), ao_range(2), &
                                                            ao_image(3)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3), r(:), &
                                                            radial_weights(:), directions(:, :), &
                                                            angular_weights(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :, :)
      TYPE(radial_difference_fields_type), INTENT(IN), &
         POINTER                                         :: own_fields
      TYPE(transition_augmentation_type), INTENT(IN)     :: potentials
      TYPE(lattice_moment_cache_type), INTENT(INOUT), &
         TARGET                                          :: cache
      INTEGER, INTENT(IN)                                :: key(5)
      TYPE(inverse_field_workspace_type), INTENT(INOUT)  :: workspace
      COMPLEX(dp), ALLOCATABLE, INTENT(INOUT)            :: gaussian_fields(:, :, :)
      INTEGER, INTENT(INOUT), POINTER                    :: field_budget
      COMPLEX(dp), INTENT(OUT)                           :: moment(:, :, :)
      LOGICAL, INTENT(OUT)                               :: valid
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: support_indices(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: local_coefficients(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: batch_delta(:, :), delta(:, :), &
                                                            gaussian(:, :), phi(:, :)
      INTEGER :: atom, aux, first, hi, ia, image, index, ir, j, kind, last, lo, max_ao, nang, nao, &
         ncomponent, nimage, np, npoint, nproj, nrow, nsupport, row, single_image(3, 1), zero(3, 1)
      INTEGER(int_8)                                     :: component_words, gaussian_words, &
                                                            point_words, support_words, words
      INTEGER, ALLOCATABLE                               :: selected_images(:)
      LOGICAL                                            :: cached_gaussian, cached_support, &
                                                            collect_support, compute_self_moment
      REAL(dp)                                           :: bounds(3, 2), position(3), radius
      REAL(dp), ALLOCATABLE :: batch_difference(:, :), batch_moment(:, :), batch_orbitals(:, :), &
         batch_self(:, :), batch_weighted(:, :), local_points(:, :), shell_potentials(:, :, :), &
         weights(:)
      REAL(dp), ALLOCATABLE, TARGET                      :: coordinates(:, :, :)
      REAL(dp), POINTER                                  :: batch_points(:, :)
      TYPE(linear_moment_type), POINTER                  :: entry, retained
      TYPE(linear_moment_type), TARGET                   :: temporary

      EXTERNAL dgemm

      valid = .FALSE.
      kind = frame%center_kinds(center)
      radius = frame%delta_cache(kind)%radius
      nang = SIZE(angular_weights)
      nrow = COUNT(r < radius .AND. radial_weights /= 0.0_dp)
      np = SIZE(frame%coefficients, 1)
      nproj = frame%projector_last(center) - frame%projector_first(center) + 1
      nao = ao_range(2) - ao_range(1) + 1
      IF (frame%atom_local) THEN
         CPASSERT(PRESENT(local_coefficients))
         CPASSERT(ALL(SHAPE(local_coefficients) == [nproj, nao]))
         CPASSERT(ALL(AIMAG(local_coefficients) == 0.0_dp))
         np = nproj
      ELSE
         CPASSERT(PRESENT(coefficient_images) .AND. PRESENT(coefficients))
      END IF
      point_words = INT(nang, int_8)*INT(nrow, int_8)
      component_words = INT(nproj, int_8)*INT(fields%nfunction, int_8)
      words = point_words*(3_int_8 + INT(fields%nfunction, int_8) + 2_int_8*INT(np, int_8)) + &
              2_int_8*component_words*INT(np, int_8)
      words = words + point_words*(component_words + INT(nao + np, int_8)) + &
              component_words*INT(nao + np, int_8)
      IF (words > INT(max_cached_lattice_field_words, int_8)) RETURN
      cached_support = ALLOCATED(support_indices)
      collect_support = .FALSE.
      IF (.NOT. cached_support) THEN
         IF (ASSOCIATED(field_budget)) collect_support = field_budget > 0
      END IF
      IF (.NOT. frame%atom_local) THEN
         support_words = (INT(SIZE(coefficient_images, 2), int_8)*STORAGE_SIZE(0) + &
                          STORAGE_SIZE(0.0_dp) - 1)/STORAGE_SIZE(0.0_dp)
         IF (words + support_words > INT(max_cached_lattice_field_words, int_8)) collect_support = .FALSE.
      END IF
      moment = CMPLX(0.0_dp, 0.0_dp, dp)
      valid = .TRUE.
      IF (nrow == 0 .OR. nproj == 0) RETURN
      IF (ALLOCATED(potentials%potential_fields)) THEN
         IF (potentials%potential_fields%zero_values) THEN
            RETURN
         END IF
      END IF
      position = frame%positions(:, frame%center_atoms(center)) + MATMUL(frame%cell, REAL(center_image, dp))
      ALLOCATE (coordinates(3, nang, nrow), local_points(3, nang), shell_potentials(nang, fields%nfunction, nrow), weights(nang))
      row = 0
      DO ir = 1, SIZE(r)
         IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
         row = row + 1
         local_points(:, :) = r(ir)*directions
         DO ia = 1, nang
            coordinates(:, ia, row) = position + local_points(:, ia)
         END DO
         IF (ALLOCATED(potentials%potential_fields)) THEN
            shell_potentials(:, :, row) = potentials%potential_fields%values(:, :, row)
         ELSE
            CALL gaussian_coulomb_fields_evaluate_batch(fields, coordinates(:, :, row) - SPREAD(auxiliary_center, 2, nang), &
                                                        shell_potentials(:, :, row))
         END IF
      END DO
      ! Exact zeros require no Gaussian or coupled difference fields. In particular, leave
      ! the shared Gaussian cache unallocated rather than exposing uninitialized rows later.
      IF (ALL(shell_potentials == 0.0_dp)) RETURN
      ! The overlap entry fixes all Gaussian arguments across auxiliary shells. Retain their
      ! values within its original lifetime, sharing the budget with the other point fields.
      cached_gaussian = ALLOCATED(gaussian_fields)
      IF (cached_gaussian) THEN
         CPASSERT(ALL(SHAPE(gaussian_fields) == [nang, nao, nrow]))
      ELSE IF (ASSOCIATED(field_budget)) THEN
         gaussian_words = 2_int_8*INT(nang, int_8)*INT(nao, int_8)*INT(nrow, int_8)
         IF (gaussian_words <= INT(field_budget, int_8)) THEN
            ALLOCATE (gaussian_fields(nang, nao, nrow))
            field_budget = field_budget - INT(gaussian_words)
         END IF
      END IF
      ! Fill a new Gaussian cache in one point batch when the existing scratch limit permits it.
      ! The contractions below retain their original radial-row order.
      batch_points(1:3, 1:nang*nrow) => coordinates
      single_image(:, 1) = ao_image
      IF (.NOT. cached_gaussian .AND. ALLOCATED(gaussian_fields)) THEN
         max_ao = MAXVAL(frame%ao_last - frame%ao_first + 1)
         gaussian_words = words + INT(nang, int_8)*INT(nrow, int_8)* &
                          (2_int_8*INT(MAX(0, max_ao - np), int_8) + INT(max_ao + 3, int_8))
         IF (gaussian_words <= INT(max_cached_lattice_field_words, int_8)) THEN
            ALLOCATE (batch_delta(nang*nrow, MAX(np, max_ao)))
            gaussian_fields = CMPLX(0.0_dp, 0.0_dp, dp)
            DO atom = 1, SIZE(frame%bases)
               first = frame%ao_first(atom)
               last = frame%ao_last(atom)
               lo = MAX(first, ao_range(1))
               hi = MIN(last, ao_range(2))
               IF (hi < lo) CYCLE
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, batch_points, &
                                                   frame%positions(:, atom), frame%cell, single_image, &
                                                   [0.0_dp, 0.0_dp, 0.0_dp], batch_delta(:, :last - first + 1))
               DO row = 1, nrow
                  gaussian_fields(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1, row) = &
                     2.0_dp*batch_delta((row - 1)*nang + 1:row*nang, lo - first + 1:hi - first + 1)
               END DO
            END DO
            cached_gaussian = .TRUE.
         END IF
      END IF
      ALLOCATE (delta(nang, MAX(np, nproj)), &
                gaussian(nang, MAXVAL(frame%ao_last - frame%ao_first + 1)), phi(nang, nao))
      IF (.NOT. ALLOCATED(workspace%gaussian)) ALLOCATE (workspace%gaussian(SIZE(frame%bases)))
      npoint = nang*nrow
      ncomponent = nproj*fields%nfunction
      ALLOCATE (batch_weighted(npoint, ncomponent), batch_orbitals(npoint, nao), &
                batch_moment(ncomponent, nao), batch_self(ncomponent, np))
      compute_self_moment = .FALSE.
      IF (frame%atom_local) THEN
         ! The local Delta*V*Delta integral does not depend on the Gaussian range or W.
         CALL lattice_moment_entry(cache, [center, 0, 0, 0, 0, 0, key], &
                                   nproj, nproj, fields%nfunction, retained)
         ENTRY => temporary
         IF (ASSOCIATED(retained)) ENTRY => retained
         compute_self_moment = .NOT. ALLOCATED(entry%values)
         IF (compute_self_moment) THEN
            ALLOCATE (entry%values(nproj, nproj, fields%nfunction), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
         END IF
      END IF
      IF (compute_self_moment .OR. .NOT. frame%atom_local) ALLOCATE (batch_difference(npoint, np))
      row = 0
      zero = 0
      single_image(:, 1) = ao_image
      DO ir = 1, SIZE(r)
         IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
         row = row + 1
         local_points(:, :) = r(ir)*directions
         IF (ASSOCIATED(own_fields)) THEN
            delta(:, :nproj) = own_fields%values(:, :, row)
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(kind), local_points, &
                                            [0.0_dp, 0.0_dp, 0.0_dp], frame%cell, zero, &
                                            [0.0_dp, 0.0_dp, 0.0_dp], delta(:, :nproj))
         END IF
         weights(:) = 0.5_dp*radial_weights(ir)*angular_weights
         IF (cached_gaussian) THEN
            phi(:, :) = gaussian_fields(:, :, row)
         ELSE
            phi = CMPLX(0.0_dp, 0.0_dp, dp)
            DO atom = 1, SIZE(frame%bases)
               first = frame%ao_first(atom)
               last = frame%ao_last(atom)
               lo = MAX(first, ao_range(1))
               hi = MIN(last, ao_range(2))
               IF (hi < lo) CYCLE
               CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, coordinates(:, :, row), &
                                                   frame%positions(:, atom), frame%cell, single_image, &
                                                   [0.0_dp, 0.0_dp, 0.0_dp], gaussian(:, :last - first + 1), &
                                                   workspace=workspace%gaussian(atom))
               phi(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1) = 2.0_dp*gaussian(:, lo - first + 1:hi - first + 1)
            END DO
            IF (ALLOCATED(gaussian_fields)) gaussian_fields(:, :, row) = phi
         END IF
         ! The fields use explicit images at zero phase. Coupled coefficients enter after integration.
         batch_orbitals((row - 1)*nang + 1:row*nang, :) = REAL(phi, dp)
         IF (compute_self_moment) batch_difference((row - 1)*nang + 1:row*nang, :) = REAL(delta(:, :nproj), dp)
         DO aux = 1, fields%nfunction
            DO j = 1, nproj
               batch_weighted((row - 1)*nang + 1:row*nang, (aux - 1)*nproj + j) = &
                  REAL(delta(:, j), dp)*(weights*shell_potentials(:, aux, row))
            END DO
         END DO
      END DO
      CALL dgemm('T', 'N', ncomponent, nao, npoint, 1.0_dp, batch_weighted, npoint, &
                 batch_orbitals, npoint, 0.0_dp, batch_moment, ncomponent)
      IF (frame%atom_local) THEN
         IF (compute_self_moment) THEN
            CALL dgemm('T', 'N', ncomponent, nproj, npoint, 1.0_dp, batch_weighted, npoint, &
                       batch_difference, npoint, 0.0_dp, batch_self, ncomponent)
         END IF
         DO aux = 1, fields%nfunction
            IF (compute_self_moment) THEN
               entry%values(:, :, aux) = batch_self((aux - 1)*nproj + 1:aux*nproj, :)
            ELSE
               batch_self((aux - 1)*nproj + 1:aux*nproj, :) = REAL(entry%values(:, :, aux), dp)
            END IF
         END DO
         batch_moment(:, :) = batch_moment - MATMUL(batch_self, REAL(local_coefficients, dp))
         IF (.NOT. ASSOCIATED(retained)) DEALLOCATE (temporary%values)
      END IF
      DO aux = 1, fields%nfunction
         moment(:, :, aux) = batch_moment((aux - 1)*nproj + 1:aux*nproj, :)
      END DO
      IF (frame%atom_local) RETURN
      nimage = SIZE(coefficient_images, 2)
      IF (cached_support) THEN
         nimage = SIZE(support_indices)
      ELSE
         bounds(:, 1) = MINVAL(batch_points, DIM=2)
         bounds(:, 2) = MAXVAL(batch_points, DIM=2)
      END IF
      IF (collect_support) ALLOCATE (selected_images(nimage))
      nsupport = 0
      DO index = 1, nimage
         image = index
         IF (cached_support) image = support_indices(index)
         single_image(:, 1) = ao_image - coefficient_images(:, image)
         IF (.NOT. cached_support) THEN
            IF (.NOT. qs_upf_inverse_lattice_intersects(frame, bounds, single_image(:, 1))) CYCLE
            IF (collect_support) THEN
               nsupport = nsupport + 1
               selected_images(nsupport) = image
            END IF
         END IF
         ! A zero Gaussian range marks primitive difference integrals, disjoint from
         ! the positive native AO ranges used for the complete linear moments.
         CALL lattice_moment_entry(cache, [center, 0, 0, single_image(:, 1) - center_image, key], &
                                   nproj, np, fields%nfunction, retained)
         ENTRY => temporary
         IF (ASSOCIATED(retained)) ENTRY => retained
         IF (.NOT. ALLOCATED(entry%values)) THEN
            ALLOCATE (entry%values(nproj, np, fields%nfunction), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
            IF (.NOT. ALLOCATED(batch_delta)) ALLOCATE (batch_delta(npoint, np))
            CALL qs_upf_inverse_lattice_delta_fields(frame, batch_points, single_image(:, 1), batch_delta(:, :np))
            batch_difference(:, :) = REAL(batch_delta(:, :np), dp)
            CALL dgemm('T', 'N', ncomponent, np, npoint, 1.0_dp, batch_weighted, npoint, &
                       batch_difference, npoint, 0.0_dp, batch_self, ncomponent)
            DO aux = 1, fields%nfunction
               entry%values(:, :, aux) = batch_self((aux - 1)*nproj + 1:aux*nproj, :)
            END DO
         END IF
         DO aux = 1, fields%nfunction
            CALL field_product(entry%values(:, :, aux), coefficients(:, ao_range(1):ao_range(2), image), &
                               moment(:, :, aux), .TRUE., .FALSE., .FALSE., -1.0_dp)
         END DO
         IF (.NOT. ASSOCIATED(retained)) DEALLOCATE (temporary%values)
      END DO
      IF (collect_support) THEN
         ! This overlap fixes the geometry, AO image and quadrature across auxiliary shells.
         ! Retain only the original support decisions, in the original coefficient order.
         support_words = (INT(nsupport, int_8)*STORAGE_SIZE(0) + STORAGE_SIZE(0.0_dp) - 1)/STORAGE_SIZE(0.0_dp)
         IF (support_words <= INT(field_budget, int_8)) THEN
            ALLOCATE (support_indices, SOURCE=selected_images(:nsupport))
            field_budget = field_budget - INT(support_words)
         END IF
      END IF
   END SUBROUTINE lattice_factored_moment

! **************************************************************************************************
!> \brief Reuse rigid original difference fields across AO pairs, images and auxiliary shells.
!>        The enclosing tensor assembly fixes the radial tables. Actual radial and angular
!>        nodes are checked before reuse. An unavailable or oversized entry retains evaluation.
!> \param frame Original reconstruction data for this assembly.
!> \param kind Original atomic-kind index.
!> \param r Original radial nodes.
!> \param radial_weights Original radial measures, selecting the active rows.
!> \param directions Original angular nodes.
!> \param cache Assembly-local fields and remaining shared payload budget, in DP words.
!> \param fields Reusable entry or null when the original evaluation must be retained.
! **************************************************************************************************
   SUBROUTINE lattice_difference_fields(frame, kind, r, radial_weights, directions, cache, fields)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: kind
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), directions(:, :)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), TARGET                           :: cache
      TYPE(radial_difference_fields_type), INTENT(OUT), &
         POINTER                                         :: fields

      INTEGER                                            :: ir, nang, np, nrow, row, zero(3, 1)
      INTEGER(int_8)                                     :: words
      REAL(dp) :: radius, local_points(3, SIZE(directions, 2))
      LOGICAL                                            :: active(SIZE(r))

      NULLIFY (fields)
      radius = frame%delta_cache(kind)%radius
      active = r < radius .AND. radial_weights /= 0.0_dp
      nang = SIZE(directions, 2)
      np = frame%delta_cache(kind)%nproj
      nrow = COUNT(active)
      IF (.NOT. ALLOCATED(cache%radial_fields)) ALLOCATE (cache%radial_fields(SIZE(frame%delta_cache)))
      ASSOCIATE (ENTRY => cache%radial_fields(kind))
         IF (ALLOCATED(entry%values)) THEN
            IF (.NOT. ALL(SHAPE(entry%values) == [nang, np, nrow])) RETURN
            IF (.NOT. ALL(entry%radii == PACK(r, active))) RETURN
            IF (.NOT. ALL(entry%directions == directions)) RETURN
         ELSE
            words = 2_int_8*INT(nang, int_8)*INT(np, int_8)*INT(nrow, int_8) + &
                    INT(nrow, int_8) + SIZE(directions, KIND=int_8)
            IF (words > INT(cache%potential_words, int_8)) RETURN
            ALLOCATE (entry%values(nang, np, nrow))
            ALLOCATE (entry%radii, SOURCE=PACK(r, active))
            ALLOCATE (entry%directions, SOURCE=directions)
            cache%potential_words = cache%potential_words - INT(words)
            row = 0
            zero = 0
            DO ir = 1, SIZE(r)
               IF (.NOT. active(ir)) CYCLE
               row = row + 1
               local_points(:, :) = r(ir)*directions
               CALL upf_radial_fields_periodic(frame%delta_cache(kind), local_points, &
                                               [0.0_dp, 0.0_dp, 0.0_dp], frame%cell, zero, &
                                               [0.0_dp, 0.0_dp, 0.0_dp], entry%values(:, :, row))
            END DO
         END IF
      END ASSOCIATE
      fields => cache%radial_fields(kind)
   END SUBROUTINE lattice_difference_fields

! **************************************************************************************************
!> \brief Form or accumulate a complex field product without transpose or result temporaries.
!>        Conjugate-transposed factors preserve the original point and projector ordering.
!> \param left ...
!> \param right ...
!> \param RESULT ...
!> \param accumulate Whether to add to the existing result.
!> \param adjoint_left Conjugate transpose the left factor.
!> \param adjoint_right Conjugate transpose the right factor.
!> \param factor Optional real multiplier of the product.
! **************************************************************************************************
   SUBROUTINE field_product(left, right, RESULT, accumulate, adjoint_left, adjoint_right, factor)
      COMPLEX(dp), CONTIGUOUS, INTENT(IN)                :: left(:, :), right(:, :)
      COMPLEX(dp), CONTIGUOUS, INTENT(INOUT)             :: result(:, :)
      LOGICAL, INTENT(IN)                                :: accumulate, adjoint_left, adjoint_right
      REAL(dp), INTENT(IN), OPTIONAL                     :: factor

      CHARACTER(LEN=1)                                   :: transa, transb
      INTEGER                                            :: k, m, n, right_k
      REAL(dp)                                           :: alpha

      EXTERNAL zgemm

      m = SIZE(left, 1)
      k = SIZE(left, 2)
      transa = 'N'
      IF (adjoint_left) THEN
         m = SIZE(left, 2)
         k = SIZE(left, 1)
         transa = 'C'
      END IF
      right_k = SIZE(right, 1)
      n = SIZE(right, 2)
      transb = 'N'
      IF (adjoint_right) THEN
         right_k = SIZE(right, 2)
         n = SIZE(right, 1)
         transb = 'C'
      END IF
      CPASSERT(right_k == k .AND. ALL(SHAPE(RESULT) == [m, n]))
      IF (m == 0 .OR. n == 0 .OR. k == 0) THEN
         IF (.NOT. accumulate) RESULT = CMPLX(0.0_dp, 0.0_dp, dp)
         RETURN
      END IF
      alpha = 1.0_dp
      IF (PRESENT(factor)) alpha = factor
      CALL zgemm(transa, transb, m, n, k, CMPLX(alpha, 0.0_dp, dp), left, MAX(1, SIZE(left, 1)), &
                 right, MAX(1, SIZE(right, 1)), CMPLX(MERGE(1.0_dp, 0.0_dp, accumulate), 0.0_dp, dp), RESULT, m)
   END SUBROUTINE field_product

! **************************************************************************************************
!> \brief Validate the full physical coefficient domain of a general inverse transition.
!>        Missing translations are zeros of the supplied finite representation. The caller owns
!>        its full interior/exterior residual and tail qualification. These coefficients are
!>        never inferred from a single Bloch frame or from a discrete reciprocal transform.
!> \param frame ...
!> \param images ...
!> \param coefficients ...
!> \param response ...
!> \param derivatives ...
! **************************************************************************************************
   SUBROUTINE check_coupled_lattice(frame, images, coefficients, response, derivatives)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN), OPTIONAL                      :: images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients(:, :, :), response(:, :, :)
      LOGICAL, INTENT(IN)                                :: derivatives

      INTEGER                                            :: i, j

      IF (frame%atom_local) THEN
         CPASSERT(.NOT. PRESENT(images))
         CPASSERT(.NOT. PRESENT(coefficients) .AND. .NOT. PRESENT(response))
         RETURN
      END IF
      CPASSERT(.NOT. frame%direct)
      CPASSERT(PRESENT(images) .AND. PRESENT(coefficients))
      CPASSERT(SIZE(images, 1) == 3 .AND. SIZE(images, 2) > 0)
      IF (ANY(SHAPE(coefficients) /= [SIZE(frame%coefficients, 1), SIZE(frame%coefficients, 2), SIZE(images, 2)])) THEN
         CPABORT("Invalid coupled lattice coefficient dimensions")
      END IF
      CPASSERT(ALL(images*SPREAD(frame%periodicity, 2, SIZE(images, 2)) == images))
      DO i = 1, SIZE(images, 2)
         DO j = 1, i - 1
            CPASSERT(ANY(images(:, i) /= images(:, j)))
         END DO
      END DO
      IF (derivatives) THEN
         CPASSERT(PRESENT(response))
         CPASSERT(ALL(SHAPE(response) == SHAPE(coefficients)))
      ELSE
         CPASSERT(.NOT. PRESENT(response))
      END IF
   END SUBROUTINE check_coupled_lattice

! **************************************************************************************************
!> \brief Hard-projector overlaps for one relative Gaussian image, without a reciprocal phase.
!> \param frame ...
!> \param center ...
!> \param ao_range ...
!> \param image Gaussian image relative to the projector's cell.
!> \param coefficients ...
!> \param response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param coefficient_images ...
!> \param coupled_coefficients ...
!> \param coupled_response ...
!> \param projection_cache Optional fixed-geometry projector values and Cartesian derivatives.
! **************************************************************************************************
   SUBROUTINE lattice_coefficients(frame, center, ao_range, image, coefficients, response, atom_response, cell_response, &
                                   coefficient_images, coupled_coefficients, coupled_response, projection_cache)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, ao_range(2), image(3)
      COMPLEX(dp), INTENT(OUT)                           :: coefficients(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: projection_cache

      COMPLEX(dp), ALLOCATABLE                           :: dfull(:, :), full(:, :)
      INTEGER                                            :: atom, axis, b, first, hi, images(3, 1), &
                                                            kind, last, lo, nproj, q
      REAL(dp)                                           :: direction(3)
      TYPE(lattice_projection_entry_type), POINTER       :: entry

      IF (.NOT. frame%atom_local) THEN
         CPASSERT(PRESENT(coefficient_images) .AND. PRESENT(coupled_coefficients))
         coefficients = CMPLX(0.0_dp, 0.0_dp, dp)
         IF (PRESENT(response)) THEN
            CPASSERT(PRESENT(coupled_response))
            response = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
         DO q = 1, SIZE(coefficient_images, 2)
            IF (ANY(coefficient_images(:, q) /= image)) CYCLE
            coefficients(:, :) = coupled_coefficients(frame%projector_first(center):frame%projector_last(center), &
                                                      ao_range(1):ao_range(2), q)
            IF (PRESENT(response)) THEN
               response(:, :) = coupled_response(frame%projector_first(center):frame%projector_last(center), &
                                                 ao_range(1):ao_range(2), q)
            END IF
            EXIT
         END DO
         RETURN
      END IF
      atom = frame%center_atoms(center)
      kind = frame%center_kinds(center)
      nproj = frame%atomic_cache(kind)%hard%nproj
      images(:, 1) = image
      coefficients = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(response)) response = CMPLX(0.0_dp, 0.0_dp, dp)
      DO b = 1, SIZE(frame%bases)
         first = frame%ao_first(b)
         last = frame%ao_last(b)
         lo = MAX(first, ao_range(1))
         hi = MIN(last, ao_range(2))
         IF (hi < lo) CYCLE
         ALLOCATE (full(nproj, last - first + 1))
         NULLIFY (ENTRY)
         IF (PRESENT(projection_cache)) THEN
            CALL lattice_projection_entry(projection_cache, [center, b, image], nproj, last - first + 1, ENTRY)
         END IF
         IF (PRESENT(response)) THEN
            CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
            ALLOCATE (dfull(nproj, last - first + 1))
            IF (ASSOCIATED(ENTRY)) THEN
               IF (ALLOCATED(entry%values)) THEN
                  IF (SIZE(entry%values, 3) == 1) DEALLOCATE (entry%values)
               END IF
               IF (.NOT. ALLOCATED(entry%values)) THEN
                  ALLOCATE (entry%values(nproj, last - first + 1, 4))
                  DO axis = 1, 3
                     direction = 0.0_dp
                     direction(axis) = 1.0_dp
                     CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(kind)%hard, &
                                                        frame%positions(:, atom), frame%positions(:, b), frame%cell, images, &
                                                        [0.0_dp, 0.0_dp, 0.0_dp], full, dfull, ao_response=direction)
                     entry%values(:, :, axis + 1) = dfull
                  END DO
                  entry%values(:, :, 1) = full
               END IF
               CPASSERT(ALL(SHAPE(entry%values) == [nproj, last - first + 1, 4]))
               full(:, :) = entry%values(:, :, 1)
               direction = atom_response(:, b) - atom_response(:, atom) + MATMUL(cell_response, REAL(image, dp))
               dfull = CMPLX(0.0_dp, 0.0_dp, dp)
               DO axis = 1, 3
                  dfull(:, :) = dfull + direction(axis)*entry%values(:, :, axis + 1)
               END DO
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(kind)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, images, &
                                                  [0.0_dp, 0.0_dp, 0.0_dp], full, dfull, &
                                                  atom_response(:, atom), atom_response(:, b), cell_response)
            END IF
            response(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1) = dfull(:, lo - first + 1:hi - first + 1)
            DEALLOCATE (dfull)
         ELSE
            IF (ASSOCIATED(ENTRY)) THEN
               IF (.NOT. ALLOCATED(entry%values)) THEN
                  ALLOCATE (entry%values(nproj, last - first + 1, 1))
                  CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(kind)%hard, &
                                                     frame%positions(:, atom), frame%positions(:, b), frame%cell, images, &
                                                     [0.0_dp, 0.0_dp, 0.0_dp], full)
                  entry%values(:, :, 1) = full
               END IF
               full(:, :) = entry%values(:, :, 1)
            ELSE
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(kind)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, images, &
                                                  [0.0_dp, 0.0_dp, 0.0_dp], full)
            END IF
         END IF
         coefficients(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1) = full(:, lo - first + 1:hi - first + 1)
         DEALLOCATE (full)
      END DO
   END SUBROUTINE lattice_coefficients

! **************************************************************************************************
!> \brief Transpose original local hard-projector overlaps directly into atom and cell geometry.
!> \param frame Original local reconstruction, including the direct representation.
!> \param center Reconstruction center.
!> \param ao_range Original Gaussian columns.
!> \param image Actual relative Gaussian translation.
!> \param covector Derivative with respect to the local projector overlaps.
!> \param atom_geometry Accumulated Cartesian energy derivatives.
!> \param cell_geometry Accumulated lattice derivatives at fixed Cartesian atoms.
!> \param cache Assembly-local projector values and Cartesian derivatives.
! **************************************************************************************************
   SUBROUTINE lattice_projection_adjoint(frame, center, ao_range, image, covector, atom_geometry, cell_geometry, cache)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, ao_range(2), image(3)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :)
      REAL(dp), INTENT(INOUT)                            :: atom_geometry(:, :), cell_geometry(3, 3)
      TYPE(lattice_potential_cache_type), &
         INTENT(INOUT), TARGET                           :: cache

      COMPLEX(dp), ALLOCATABLE                           :: gradient(:, :), values(:, :)
      INTEGER                                            :: atom, axis, b, first, hi, images(3, 1), &
                                                            kind, last, lo, np
      REAL(dp)                                           :: direction(3), total
      TYPE(lattice_projection_entry_type), POINTER       :: entry
      TYPE(lattice_projection_entry_type), TARGET        :: temporary

      CPASSERT(frame%atom_local)
      atom = frame%center_atoms(center)
      kind = frame%center_kinds(center)
      np = frame%atomic_cache(kind)%hard%nproj
      CPASSERT(ALL(SHAPE(covector) == [np, ao_range(2) - ao_range(1) + 1]))
      images(:, 1) = image
      DO b = 1, SIZE(frame%bases)
         first = frame%ao_first(b)
         last = frame%ao_last(b)
         lo = MAX(first, ao_range(1))
         hi = MIN(last, ao_range(2))
         IF (hi < lo) CYCLE
         CALL lattice_projection_entry(cache, [center, b, image], np, last - first + 1, ENTRY)
         IF (.NOT. ASSOCIATED(ENTRY)) ENTRY => temporary
         IF (ALLOCATED(entry%values)) THEN
            IF (SIZE(entry%values, 3) == 1) DEALLOCATE (entry%values)
         END IF
         IF (.NOT. ALLOCATED(entry%values)) THEN
            ALLOCATE (entry%values(np, last - first + 1, 4), values(np, last - first + 1), &
                      gradient(np, last - first + 1))
            DO axis = 1, 3
               direction = 0.0_dp
               direction(axis) = 1.0_dp
               CALL qs_upf_inverse_atomic_overlap(frame%bases(b)%gto_basis_set, frame%atomic_cache(kind)%hard, &
                                                  frame%positions(:, atom), frame%positions(:, b), frame%cell, images, &
                                                  [0.0_dp, 0.0_dp, 0.0_dp], values, gradient, ao_response=direction)
               entry%values(:, :, axis + 1) = gradient
            END DO
            entry%values(:, :, 1) = values
            DEALLOCATE (values, gradient)
         END IF
         DO axis = 1, 3
            total = REAL(SUM(CONJG(covector(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1))* &
                             entry%values(:, lo - first + 1:hi - first + 1, axis + 1)), dp)
            atom_geometry(axis, b) = atom_geometry(axis, b) + total
            atom_geometry(axis, atom) = atom_geometry(axis, atom) - total
            cell_geometry(axis, :) = cell_geometry(axis, :) + total*REAL(image, dp)
         END DO
         IF (ALLOCATED(temporary%values)) DEALLOCATE (temporary%values)
      END DO
   END SUBROUTINE lattice_projection_adjoint

! **************************************************************************************************
!> \brief Local INVERSE_1C soft-plus-Gaussian and difference fields for one Gaussian image.
!> \param frame ...
!> \param ao_range ...
!> \param image ...
!> \param points ...
!> \param delta Original difference field on the moving integration sphere.
!> \param coefficients Hard projector overlaps for this AO image.
!> \param complete ...
!> \param difference ...
!> \param workspace ...
!> \param complete_response ...
!> \param difference_response ...
!> \param coefficients_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param point_response ...
!> \param derivatives ...
!> \param coefficient_images ...
!> \param coupled_coefficients ...
!> \param coupled_response ...
!> \param bare_gradient Optional unscaled Gaussian gradient for the coupled geometry adjoint.
! **************************************************************************************************
   SUBROUTINE lattice_residual_fields(frame, ao_range, image, points, delta, coefficients, complete, difference, &
                                      workspace, complete_response, difference_response, coefficients_response, &
                                      atom_response, cell_response, point_response, derivatives, &
                                      coefficient_images, coupled_coefficients, coupled_response, bare_gradient)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: ao_range(2), image(3)
      REAL(dp), INTENT(IN)                               :: points(:, :)
      COMPLEX(dp), INTENT(IN)                            :: delta(:, :), coefficients(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: complete(:, :), difference(:, :)
      TYPE(inverse_field_workspace_type), INTENT(INOUT)  :: workspace
      COMPLEX(dp), ALLOCATABLE, INTENT(INOUT)            :: complete_response(:, :), &
                                                            difference_response(:, :), &
                                                            coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: point_response(:, :)
      LOGICAL, INTENT(IN)                                :: derivatives
      INTEGER, INTENT(IN), OPTIONAL                      :: coefficient_images(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coupled_coefficients(:, :, :), &
                                                            coupled_response(:, :, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: bare_gradient(:, :, :)

      INTEGER                                            :: atom, first, hi, images(3, 1), last, lo, &
                                                            max_basis, np

      CPASSERT(.NOT. (PRESENT(bare_gradient) .AND. frame%atom_local .AND. derivatives))
      difference(:, :) = -MATMUL(delta, coefficients)
      IF (derivatives) difference_response(:, :) = -MATMUL(delta, coefficients_response)
      IF (.NOT. frame%atom_local) THEN
         CPASSERT(PRESENT(coefficient_images) .AND. PRESENT(coupled_coefficients))
         IF (.NOT. ALLOCATED(workspace%gaussian)) ALLOCATE (workspace%gaussian(SIZE(frame%bases)))
         IF (derivatives) THEN
            CPASSERT(PRESENT(coupled_response))
            CALL qs_upf_inverse_lattice_fields(frame, points, image, coefficient_images, &
                                               coupled_coefficients(:, ao_range(1):ao_range(2), :), ao_range, complete, &
                                               response=complete_response, &
                                               coefficients_response=coupled_response(:, ao_range(1):ao_range(2), :), &
                                               point_response=point_response, atom_response=atom_response, &
                                               cell_response=cell_response, gaussian_factor=2.0_dp, &
                                               workspace=workspace%gaussian, bare_gradient=bare_gradient)
         ELSE
            CALL qs_upf_inverse_lattice_fields(frame, points, image, coefficient_images, &
                                               coupled_coefficients(:, ao_range(1):ao_range(2), :), ao_range, complete, &
                                               gaussian_factor=2.0_dp, workspace=workspace%gaussian, bare_gradient=bare_gradient)
         END IF
         RETURN
      END IF

      np = SIZE(points, 2)
      images(:, 1) = image
      IF (.NOT. ALLOCATED(workspace%phi)) THEN
         max_basis = MAXVAL(frame%ao_last - frame%ao_first + 1)
         ALLOCATE (workspace%phi(np, max_basis))
         IF (derivatives) ALLOCATE (workspace%dphi(np, max_basis))
      END IF
      IF (.NOT. ALLOCATED(workspace%gaussian)) ALLOCATE (workspace%gaussian(SIZE(frame%bases)))
      IF (PRESENT(bare_gradient)) THEN
         CPASSERT(ALL(SHAPE(bare_gradient) == [np, ao_range(2) - ao_range(1) + 1, 3]))
         IF (.NOT. ALLOCATED(workspace%phi_gradient)) THEN
            ALLOCATE (workspace%phi_gradient(np, SIZE(workspace%phi, 2), 3))
         END IF
      END IF
      complete = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (derivatives) THEN
         complete_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      DO atom = 1, SIZE(frame%bases)
         first = frame%ao_first(atom)
         last = frame%ao_last(atom)
         lo = MAX(first, ao_range(1))
         hi = MIN(last, ao_range(2))
         IF (hi < lo) CYCLE
         IF (derivatives) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, images, [0.0_dp, 0.0_dp, 0.0_dp], &
                                                workspace%phi(:, :last - first + 1), &
                                                response=workspace%dphi(:, :last - first + 1), &
                                                point_response=point_response, center_response=atom_response(:, atom), &
                                                cell_response=cell_response, workspace=workspace%gaussian(atom))
            complete_response(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1) = &
               2.0_dp*workspace%dphi(:, lo - first + 1:hi - first + 1)
         ELSE IF (PRESENT(bare_gradient)) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, images, [0.0_dp, 0.0_dp, 0.0_dp], &
                                                workspace%phi(:, :last - first + 1), &
                                                gradient=workspace%phi_gradient(:, :last - first + 1, :), &
                                                workspace=workspace%gaussian(atom))
            bare_gradient(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1, :) = &
               workspace%phi_gradient(:, lo - first + 1:hi - first + 1, :)
         ELSE
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, images, [0.0_dp, 0.0_dp, 0.0_dp], &
                                                workspace%phi(:, :last - first + 1), workspace=workspace%gaussian(atom))
         END IF
         complete(:, lo - ao_range(1) + 1:hi - ao_range(1) + 1) = 2.0_dp*workspace%phi(:, lo - first + 1:hi - first + 1)
      END DO
      complete(:, :) = complete + difference
      IF (derivatives) complete_response(:, :) = complete_response + difference_response
   END SUBROUTINE lattice_residual_fields

! **************************************************************************************************
!> \brief Return the coefficient covectors of one original center/image RI correction.
!>        The real energy variation is Re sum(conjg(G)*dC). Both coefficient factors and
!>        the complete intercenter soft fields are retained, together with the independent Q.
!>        Geometry, radial data and the auxiliary shell are fixed in this partial adjoint.
!>        Its coefficient covectors must subsequently pass through their defining inverse solve.
!>        This owner-local routine performs no MPI reduction and adds no occupation factors.
!>        Optional full geometry covectors hold W, reduced k and original radial rules fixed.
!> \param left_frame ...
!> \param right_frame ...
!> \param center ...
!> \param left_range ...
!> \param right_range ...
!> \param fields ...
!> \param auxiliary_center ...
!> \param augmentation ...
!> \param r ...
!> \param radial_weights ...
!> \param directions ...
!> \param angular_weights ...
!> \param covector Owner's complex derivative, ordered (left AO,right AO,RI function).
!> \param left_coefficients_covector All left projector rows and selected left AO columns.
!> \param right_coefficients_covector All right projector rows and selected right AO columns.
!> \param image_shift ...
!> \param auxiliary_images Optional fixed auxiliary Gaussian images, at fixed Gamma.
!> \param augmentation_integrals Optional workspace valid for this center/image, geometry and RI shell.
!> \param atom_geometry Optional derivatives with respect to every native center.
!> \param cell_geometry Optional lattice derivative at fixed native and auxiliary centers.
!> \param auxiliary_geometry Optional derivative with respect to the supplied auxiliary center.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_hfx_center_adjoint(left_frame, right_frame, center, left_range, right_range, &
                                                fields, auxiliary_center, augmentation, r, radial_weights, &
                                                directions, angular_weights, covector, left_coefficients_covector, &
                                               right_coefficients_covector, image_shift, auxiliary_images, augmentation_integrals, &
                                                atom_geometry, cell_geometry, auxiliary_geometry)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: left_frame, right_frame
      INTEGER, INTENT(IN)                                :: center, left_range(2), right_range(2)
      TYPE(gaussian_coulomb_fields_type), INTENT(IN)     :: fields
      REAL(dp), INTENT(IN)                               :: auxiliary_center(3)
      TYPE(uspp_augmentation_type), INTENT(IN)           :: augmentation
      REAL(dp), INTENT(IN)                               :: r(:), radial_weights(:), &
                                                            directions(:, :), angular_weights(:)
      COMPLEX(dp), INTENT(IN)                            :: covector(:, :, :)
      COMPLEX(dp), INTENT(OUT) :: left_coefficients_covector(:, :), &
         right_coefficients_covector(:, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: image_shift(3), auxiliary_images(:, :)
      TYPE(transition_augmentation_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: augmentation_integrals
      REAL(dp), INTENT(OUT), OPTIONAL                    :: atom_geometry(:, :), &
                                                            cell_geometry(3, 3), &
                                                            auxiliary_geometry(3)

      COMPLEX(dp)                                        :: phase
      COMPLEX(dp), ALLOCATABLE :: cl(:, :), cr(:, :), dl(:, :), dr(:, :), gcl(:, :), gcr(:, :), &
         gdl(:, :), gdr(:, :), q(:, :), unused_c(:, :), unused_d(:, :), work(:, :)
      INTEGER                                            :: atom, aux, axis, column, ia, ir, j, &
                                                            kind, nang, nl, nr, p, projectors, &
                                                            row, shift(3), t
      LOGICAL                                            :: cached, full_geometry
      REAL(dp)                                           :: point_geometry(3), position(3), radius, &
                                                            response
      REAL(dp), ALLOCATABLE :: field_cell_gradient(:, :, :), field_gradient(:, :), points(:, :), &
         potential_cell_gradient(:, :, :, :), potential_covector(:), potential_gradient(:, :, :), &
         potentials(:, :), unused_points(:, :), weighted_potential(:), weights(:)
      TYPE(inverse_field_workspace_type)                 :: left_fields, right_fields
      TYPE(transition_augmentation_type), POINTER        :: qi
      TYPE(transition_augmentation_type), TARGET         :: temporary_augmentation

      IF (PRESENT(auxiliary_images)) THEN
         CPASSERT(SIZE(auxiliary_images, 1) == 3)
         CPASSERT(ALL(left_frame%reduced_k == 0.0_dp))
         CPASSERT(ALL(right_frame%reduced_k == 0.0_dp))
      END IF
      CPASSERT(center >= 1 .AND. center <= SIZE(left_frame%center_atoms))
      CPASSERT(center <= SIZE(right_frame%center_atoms))
      atom = left_frame%center_atoms(center)
      kind = left_frame%center_kinds(center)
      IF (.NOT. (right_frame%center_atoms(center) == atom .AND. right_frame%center_kinds(center) == kind)) THEN
         CPABORT("Inconsistent transition center")
      END IF
      CPASSERT(ALL(SHAPE(left_frame%positions) == SHAPE(right_frame%positions)))
      CPASSERT(ALL(left_frame%positions == right_frame%positions))
      CPASSERT(ALL(left_frame%cell == right_frame%cell))
      CPASSERT(ALL(left_frame%periodicity == right_frame%periodicity))
      CPASSERT(left_range(1) >= 1 .AND. left_range(2) <= SIZE(left_frame%coefficients, 2))
      IF (.NOT. (right_range(1) >= 1 .AND. right_range(2) <= SIZE(right_frame%coefficients, 2))) THEN
         CPABORT("Invalid transition coefficient range")
      END IF
      nl = left_range(2) - left_range(1) + 1
      nr = right_range(2) - right_range(1) + 1
      nang = SIZE(angular_weights)
      CPASSERT(nl > 0 .AND. nr > 0 .AND. nang > 0 .AND. fields%nfunction > 0)
      CPASSERT(ALL(SHAPE(covector) == [nl, nr, fields%nfunction]))
      IF (.NOT. (ALL(SHAPE(left_coefficients_covector) == [SIZE(left_frame%coefficients, 1), nl]))) THEN
         CPABORT("Inconsistent left-coefficient covector shape")
      END IF
      IF (.NOT. (ALL(SHAPE(right_coefficients_covector) == [SIZE(right_frame%coefficients, 1), nr]))) THEN
         CPABORT("Inconsistent right-coefficient covector shape")
      END IF
      CPASSERT(SIZE(r) >= 3 .AND. SIZE(radial_weights) == SIZE(r))
      CPASSERT(ALL(r >= 0.0_dp) .AND. ALL(r(2:) > r(:SIZE(r) - 1)))
      CPASSERT(ALL(SHAPE(directions) == [3, nang]))
      CPASSERT(ABS(SUM(angular_weights) - fourpi) <= 1.0e-10_dp)
      CPASSERT(MAXVAL(ABS(SUM(directions**2, DIM=1) - 1.0_dp)) <= 1.0e-12_dp)
      projectors = left_frame%projector_last(center) - left_frame%projector_first(center) + 1
      IF (.NOT. (projectors == right_frame%projector_last(center) - right_frame%projector_first(center) + 1)) THEN
         CPABORT("Inconsistent transition projector count")
      END IF
      CPASSERT(augmentation%nproj == 0 .OR. augmentation%nproj == projectors)
      shift = 0
      IF (PRESENT(image_shift)) shift = image_shift
      CPASSERT(ALL(shift*left_frame%periodicity == shift))
      position = left_frame%positions(:, atom) + MATMUL(left_frame%cell, REAL(shift, dp))
      left_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      right_coefficients_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      full_geometry = PRESENT(atom_geometry) .OR. PRESENT(cell_geometry) .OR. PRESENT(auxiliary_geometry)
      IF (full_geometry) THEN
         IF (.NOT. (PRESENT(atom_geometry) .AND. PRESENT(cell_geometry) .AND. PRESENT(auxiliary_geometry))) THEN
            CPABORT("All explicit geometry outputs are required")
         END IF
         IF (.NOT. ALL(SHAPE(atom_geometry) == SHAPE(left_frame%positions))) THEN
            CPABORT("Invalid atomic geometry dimensions")
         END IF
         atom_geometry = 0.0_dp
         cell_geometry = 0.0_dp
         auxiliary_geometry = 0.0_dp
         ALLOCATE (potential_gradient(nang, fields%nfunction, 3), &
                   potential_cell_gradient(nang, fields%nfunction, 3, 3), field_gradient(3, fields%nfunction), &
                   field_cell_gradient(3, 3, fields%nfunction), potential_covector(nang))
      END IF
      ALLOCATE (points(3, nang), potentials(nang, fields%nfunction), weights(nang), weighted_potential(nang), work(nang, nr), &
                gcl(nang, nl), gdl(nang, nl), gcr(nang, nr), gdr(nang, nr))
      radius = MAX(left_frame%delta_cache(kind)%radius, right_frame%delta_cache(kind)%radius)
      CPASSERT(r(SIZE(r)) >= radius)
      qi => temporary_augmentation
      IF (PRESENT(augmentation_integrals)) qi => augmentation_integrals
      CALL prepare_transition_potentials(qi, fields, r, radial_weights, directions, position, auxiliary_center, &
                                         radius, left_frame%cell, auxiliary_images, full_geometry)
      cached = ALLOCATED(qi%potential_fields)
      IF (cached .AND. full_geometry) cached = ALLOCATED(qi%potential_fields%gradient)
      row = 0
      DO ir = 1, SIZE(r)
         IF (r(ir) >= radius .OR. radial_weights(ir) == 0.0_dp) CYCLE
         row = row + 1
         DO ia = 1, nang
            points(:, ia) = position + r(ir)*directions(:, ia)
         END DO
         weights(:) = 0.5_dp*radial_weights(ir)*angular_weights
         CALL residual_fields(left_frame, center, left_range, points, cl, dl, unused_c, unused_d, &
                              unused_points, derivatives=.FALSE., shift=shift, workspace=left_fields, &
                              geometry_gradients=full_geometry)
         CALL residual_fields(right_frame, center, right_range, points, cr, dr, unused_c, unused_d, &
                              unused_points, derivatives=.FALSE., shift=shift, workspace=right_fields, &
                              geometry_gradients=full_geometry)
         DO ia = 1, nang
            IF (full_geometry) THEN
               field_cell_gradient = 0.0_dp
               IF (cached) THEN
                  CALL transition_potential_point(qi%potential_fields, ia, row, potentials(ia, :))
                  field_gradient(:, :) = qi%potential_fields%gradient(:, :, ia, row)
                  IF (PRESENT(auxiliary_images)) THEN
                     field_cell_gradient(:, :, :) = qi%potential_fields%cell_gradient(:, :, :, ia, row)
                  END IF
               ELSE IF (PRESENT(auxiliary_images)) THEN
                  CALL gaussian_coulomb_fields_periodic(fields, points(:, ia) - auxiliary_center, left_frame%cell, &
                                                        auxiliary_images, potentials(ia, :), field_gradient, field_cell_gradient)
               ELSE
                  CALL gaussian_coulomb_fields_evaluate(fields, points(:, ia) - auxiliary_center, &
                                                        potentials(ia, :), field_gradient)
               END IF
               potential_gradient(ia, :, :) = TRANSPOSE(field_gradient)
               DO column = 1, 3
                  potential_cell_gradient(ia, :, :, column) = TRANSPOSE(field_cell_gradient(:, column, :))
               END DO
            ELSE IF (cached) THEN
               CALL transition_potential_point(qi%potential_fields, ia, row, potentials(ia, :))
            ELSE IF (PRESENT(auxiliary_images)) THEN
               CALL gaussian_coulomb_fields_periodic(fields, points(:, ia) - auxiliary_center, left_frame%cell, &
                                                     auxiliary_images, potentials(ia, :))
            ELSE
               CALL gaussian_coulomb_fields_evaluate(fields, points(:, ia) - auxiliary_center, potentials(ia, :))
            END IF
         END DO
         gcl = CMPLX(0.0_dp, 0.0_dp, dp)
         gdl = CMPLX(0.0_dp, 0.0_dp, dp)
         gcr = CMPLX(0.0_dp, 0.0_dp, dp)
         gdr = CMPLX(0.0_dp, 0.0_dp, dp)
         point_geometry = 0.0_dp
         DO aux = 1, fields%nfunction
            weighted_potential(:) = weights*potentials(:, aux)
            DO j = 1, nr
               work(:, j) = cr(:, j)*weighted_potential
            END DO
            CALL field_product(work, covector(:, :, aux), gdl, .TRUE., .FALSE., .TRUE.)
            DO j = 1, nr
               work(:, j) = dr(:, j)*weighted_potential
            END DO
            CALL field_product(work, covector(:, :, aux), gcl, .TRUE., .FALSE., .TRUE.)
            CALL field_product(cl, covector(:, :, aux), work, .FALSE., .FALSE., .FALSE.)
            IF (full_geometry) potential_covector(:) = weights*REAL(SUM(CONJG(work)*dr, DIM=2), dp)
            DO j = 1, nr
               gdr(:, j) = gdr(:, j) + work(:, j)*weighted_potential
            END DO
            CALL field_product(dl, covector(:, :, aux), work, .FALSE., .FALSE., .FALSE.)
            IF (full_geometry) THEN
               potential_covector(:) = potential_covector + weights*REAL(SUM(CONJG(work)*cr, DIM=2), dp)
               DO axis = 1, 3
                  response = SUM(potential_covector*potential_gradient(:, aux, axis))
                  point_geometry(axis) = point_geometry(axis) + response
                  auxiliary_geometry(axis) = auxiliary_geometry(axis) - response
                  DO column = 1, 3
                     cell_geometry(axis, column) = cell_geometry(axis, column) + &
                                                   SUM(potential_covector*potential_cell_gradient(:, aux, axis, column))
                  END DO
               END DO
            END IF
            DO j = 1, nr
               gcr(:, j) = gcr(:, j) + work(:, j)*weighted_potential
            END DO
         END DO
         CALL residual_coefficients_adjoint(left_frame, center, left_fields, gcl, gdl, left_coefficients_covector)
         CALL residual_coefficients_adjoint(right_frame, center, right_fields, gcr, gdr, right_coefficients_covector)
         IF (full_geometry) THEN
            CALL residual_geometry_adjoint(left_frame, left_range, left_fields, gcl, &
                                           point_geometry, atom_geometry, cell_geometry)
            CALL residual_geometry_adjoint(right_frame, right_range, right_fields, gcr, &
                                           point_geometry, atom_geometry, cell_geometry)
            atom_geometry(:, atom) = atom_geometry(:, atom) + point_geometry
            DO axis = 1, 3
               cell_geometry(axis, :) = cell_geometry(axis, :) + point_geometry(axis)*REAL(shift, dp)
            END DO
         END IF
      END DO
      IF (augmentation%nproj == 0) RETURN
      ALLOCATE (q(projectors, projectors))
      CALL prepare_transition_augmentation(fields, augmentation, position - auxiliary_center, directions, angular_weights, &
                                           qi, full_geometry, left_frame%cell, auxiliary_images)
      phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(right_frame%reduced_k - left_frame%reduced_k, REAL(shift, dp)), dp))
      p = left_frame%projector_first(center)
      t = right_frame%projector_first(center)
      ASSOCIATE (wl => left_frame%coefficients(p:p + projectors - 1, left_range(1):left_range(2)), &
                 wr => right_frame%coefficients(t:t + projectors - 1, right_range(1):right_range(2)), &
                 gl => left_coefficients_covector(p:p + projectors - 1, :), &
                 gr => right_coefficients_covector(t:t + projectors - 1, :))
         DO aux = 1, fields%nfunction
            q(:, :) = phase*qi%values(:, :, aux)
            gl = gl + MATMUL(MATMUL(q, wr), CONJG(TRANSPOSE(covector(:, :, aux))))
            gr = gr + MATMUL(CONJG(TRANSPOSE(q)), MATMUL(wl, covector(:, :, aux)))
            IF (full_geometry) THEN
               DO axis = 1, 3
                  q(:, :) = phase*qi%gradient(:, :, aux, axis)
                  response = REAL(SUM(CONJG(covector(:, :, aux))* &
                                      MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(q, wr))), dp)
                  atom_geometry(axis, atom) = atom_geometry(axis, atom) + response
                  auxiliary_geometry(axis) = auxiliary_geometry(axis) - response
                  cell_geometry(axis, :) = cell_geometry(axis, :) + response*REAL(shift, dp)
                  IF (ALLOCATED(qi%cell_gradient)) THEN
                     DO column = 1, 3
                        q(:, :) = phase*qi%cell_gradient(:, :, aux, axis, column)
                        cell_geometry(axis, column) = cell_geometry(axis, column) + &
                                                      REAL(SUM(CONJG(covector(:, :, aux))* &
                                                               MATMUL(CONJG(TRANSPOSE(wl)), MATMUL(q, wr))), dp)
                     END DO
                  END IF
               END DO
            END IF
         END DO
      END ASSOCIATE
   END SUBROUTINE qs_upf_inverse_hfx_center_adjoint

! **************************************************************************************************
!> \brief Accumulate coefficient covectors through the complete and single-image difference fields.
!> \param frame ...
!> \param center ...
!> \param workspace Original complete and single-image radial fields from the forward evaluation.
!> \param complete_covector ...
!> \param difference_covector ...
!> \param coefficients_covector ...
! **************************************************************************************************
   SUBROUTINE residual_coefficients_adjoint(frame, center, workspace, complete_covector, difference_covector, &
                                            coefficients_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center
      TYPE(inverse_field_workspace_type), INTENT(IN)     :: workspace
      COMPLEX(dp), INTENT(IN)                            :: complete_covector(:, :), &
                                                            difference_covector(:, :)
      COMPLEX(dp), INTENT(INOUT)                         :: coefficients_covector(:, :)

      INTEGER                                            :: first, last, other

      ! Use the same radial fields that formed the forward values on this row.
      DO other = 1, SIZE(frame%center_atoms)
         first = frame%projector_first(other)
         last = frame%projector_last(other)
         coefficients_covector(first:last, :) = coefficients_covector(first:last, :) - &
                                                MATMUL(CONJG(TRANSPOSE(workspace%delta(:, first:last))), complete_covector)
         IF (other == center) THEN
            coefficients_covector(first:last, :) = coefficients_covector(first:last, :) - &
                                                   MATMUL(CONJG(TRANSPOSE(workspace%single_delta)), difference_covector)
         END IF
      END DO
   END SUBROUTINE residual_coefficients_adjoint

! **************************************************************************************************
!> \brief Geometry adjoint of the complete field at fixed W and reduced Bloch vector.
!>        Points and centers are independent here. The caller adds the motion of its radial rule.
!>        The single-image difference has no explicit response on that rule, because its point
!>        and center/image move together and the original Cartesian radial offsets remain fixed.
!> \param frame ...
!> \param ao_range ...
!> \param workspace ...
!> \param complete_covector ...
!> \param point_covector Summed derivative with respect to a common translation of all row points.
!> \param atom_covector ...
!> \param cell_covector Partial lattice derivative at fixed points and native centers.
! **************************************************************************************************
   SUBROUTINE residual_geometry_adjoint(frame, ao_range, workspace, complete_covector, &
                                        point_covector, atom_covector, cell_covector)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: ao_range(2)
      TYPE(inverse_field_workspace_type), INTENT(IN)     :: workspace
      COMPLEX(dp), INTENT(IN)                            :: complete_covector(:, :)
      REAL(dp), INTENT(INOUT)                            :: point_covector(3), atom_covector(:, :), &
                                                            cell_covector(3, 3)

      COMPLEX(dp), ALLOCATABLE                           :: radial_covector(:, :)
      INTEGER                                            :: atom, axis, column, first, last, other, &
                                                            selected_first, selected_last
      REAL(dp)                                           :: response

      DO atom = 1, SIZE(frame%bases)
         selected_first = MAX(frame%ao_first(atom), ao_range(1)) - ao_range(1) + 1
         selected_last = MIN(frame%ao_last(atom), ao_range(2)) - ao_range(1) + 1
         IF (selected_first > selected_last) CYCLE
         DO axis = 1, 3
            response = REAL(SUM(CONJG(complete_covector(:, selected_first:selected_last))* &
                                workspace%gaussian_gradient(:, selected_first:selected_last, axis)), dp)
            point_covector(axis) = point_covector(axis) + response
            atom_covector(axis, atom) = atom_covector(axis, atom) - response
            DO column = 1, 3
               cell_covector(axis, column) = cell_covector(axis, column) + &
                                             REAL(SUM(CONJG(complete_covector(:, selected_first:selected_last))* &
                                                      workspace%gaussian_cell_gradient(:, selected_first:selected_last, &
                                                                                       axis, column)), dp)
            END DO
         END DO
      END DO
      ALLOCATE (radial_covector(SIZE(complete_covector, 1), SIZE(frame%coefficients, 1)))
      radial_covector(:, :) = -MATMUL(complete_covector, &
                                      CONJG(TRANSPOSE(frame%coefficients(:, ao_range(1):ao_range(2)))))
      DO other = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(other)
         first = frame%projector_first(other)
         last = frame%projector_last(other)
         DO axis = 1, 3
            response = REAL(SUM(CONJG(radial_covector(:, first:last))* &
                                workspace%delta_gradient(:, first:last, axis)), dp)
            point_covector(axis) = point_covector(axis) + response
            atom_covector(axis, atom) = atom_covector(axis, atom) - response
            DO column = 1, 3
               cell_covector(axis, column) = cell_covector(axis, column) + &
                                             REAL(SUM(CONJG(radial_covector(:, first:last))* &
                                                      workspace%delta_cell_gradient(:, first:last, axis, column)), dp)
            END DO
         END DO
      END DO
   END SUBROUTINE residual_geometry_adjoint

! **************************************************************************************************
!> \brief Complete soft-plus-Gaussian and single-center difference in a selected native AO block.
!> \param frame ...
!> \param center ...
!> \param ao_range ...
!> \param points ...
!> \param complete ...
!> \param difference ...
!> \param complete_response ...
!> \param difference_response ...
!> \param point_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param k_response ...
!> \param coefficients_response ...
!> \param derivatives ...
!> \param shift ...
!> \param workspace Scratch arrays reused across the radial rows of this center call.
!> \param geometry_gradients Retain spatial and lattice gradients for the full geometry adjoint.
! **************************************************************************************************
   SUBROUTINE residual_fields(frame, center, ao_range, points, complete, difference, complete_response, &
                              difference_response, point_response, atom_response, cell_response, k_response, &
                              coefficients_response, derivatives, shift, workspace, geometry_gradients)
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      INTEGER, INTENT(IN)                                :: center, ao_range(2)
      REAL(dp), INTENT(IN)                               :: points(:, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(INOUT)            :: complete(:, :), difference(:, :), &
                                                            complete_response(:, :), &
                                                            difference_response(:, :)
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: point_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), k_response(3)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      LOGICAL, INTENT(IN)                                :: derivatives
      INTEGER, INTENT(IN)                                :: shift(3)
      TYPE(inverse_field_workspace_type), INTENT(INOUT)  :: workspace
      LOGICAL, INTENT(IN), OPTIONAL                      :: geometry_gradients

      INTEGER                                            :: atom, first, kind, last, max_basis, n, &
                                                            np, nproj, other, selected_first, &
                                                            selected_last, single_image(3, 1)
      LOGICAL                                            :: full_geometry

      CPASSERT(frame%atom_local .OR. frame%inverse%ready)
      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(center >= 1 .AND. center <= SIZE(frame%center_atoms))
      CPASSERT(ao_range(1) >= 1 .AND. ao_range(2) <= SIZE(frame%coefficients, 2))
      CPASSERT(ALL(shift*frame%periodicity == shift))
      np = SIZE(points, 2)
      n = ao_range(2) - ao_range(1) + 1
      nproj = SIZE(frame%coefficients, 1)
      full_geometry = .FALSE.
      IF (PRESENT(geometry_gradients)) full_geometry = geometry_gradients
      CPASSERT(.NOT. (full_geometry .AND. derivatives))
      CPASSERT(n > 0)
      IF (.NOT. ALLOCATED(complete)) ALLOCATE (complete(np, n), difference(np, n))
      CPASSERT(ALL(SHAPE(complete) == [np, n]) .AND. ALL(SHAPE(difference) == [np, n]))
      first = frame%projector_first(center)
      last = frame%projector_last(center)
      IF (.NOT. ALLOCATED(workspace%delta)) THEN
         max_basis = MAXVAL(frame%ao_last - frame%ao_first + 1)
         ALLOCATE (workspace%delta(np, nproj), workspace%single_delta(np, last - first + 1), &
                   workspace%phi(np, max_basis))
      END IF
      IF (.NOT. ALLOCATED(workspace%gaussian)) ALLOCATE (workspace%gaussian(SIZE(frame%bases)))
      CPASSERT(ALL(SHAPE(workspace%delta) == [np, nproj]))
      CPASSERT(ALL(SHAPE(workspace%single_delta) == [np, last - first + 1]))
      IF (full_geometry .AND. .NOT. ALLOCATED(workspace%delta_gradient)) THEN
         max_basis = SIZE(workspace%phi, 2)
         ALLOCATE (workspace%delta_gradient(np, nproj, 3), workspace%delta_cell_gradient(np, nproj, 3, 3), &
                   workspace%phi_gradient(np, max_basis, 3), workspace%phi_cell_gradient(np, max_basis, 3, 3), &
                   workspace%gaussian_gradient(np, n, 3), workspace%gaussian_cell_gradient(np, n, 3, 3))
      END IF
      complete = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (derivatives) THEN
         CPASSERT(ALLOCATED(point_response))
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
         CPASSERT(PRESENT(k_response) .AND. PRESENT(coefficients_response))
         CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(frame%positions)))
         CPASSERT(ALL(SHAPE(coefficients_response) == SHAPE(frame%coefficients)))
         IF (.NOT. ALLOCATED(complete_response)) ALLOCATE (complete_response(np, n), difference_response(np, n))
         IF (.NOT. ALLOCATED(workspace%ddelta)) THEN
            ALLOCATE (workspace%ddelta(np, nproj), workspace%single_ddelta(np, last - first + 1), &
                      workspace%dphi(np, SIZE(workspace%phi, 2)))
         END IF
         complete_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      ! Each intersecting native Gaussian basis is evaluated once, without unused spatial gradients.
      DO atom = 1, SIZE(frame%bases)
         first = frame%ao_first(atom)
         last = frame%ao_last(atom)
         selected_first = MAX(first, ao_range(1))
         selected_last = MIN(last, ao_range(2))
         IF (selected_first > selected_last) CYCLE
         IF (derivatives) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, frame%images, frame%reduced_k, workspace%phi(:, :last - first + 1), &
                                                response=workspace%dphi(:, :last - first + 1), &
                                                point_response=point_response, center_response=atom_response(:, atom), &
                                                cell_response=cell_response, reduced_k_response=k_response, &
                                                workspace=workspace%gaussian(atom))
            complete_response(:, selected_first - ao_range(1) + 1:selected_last - ao_range(1) + 1) = &
               2.0_dp*workspace%dphi(:, selected_first - first + 1:selected_last - first + 1)
         ELSE IF (full_geometry) THEN
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, frame%images, frame%reduced_k, workspace%phi(:, :last - first + 1), &
                                                gradient=workspace%phi_gradient(:, :last - first + 1, :), &
                                                cell_gradient=workspace%phi_cell_gradient(:, :last - first + 1, :, :), &
                                                workspace=workspace%gaussian(atom))
            workspace%gaussian_gradient(:, selected_first - ao_range(1) + 1:selected_last - ao_range(1) + 1, :) = &
               2.0_dp*workspace%phi_gradient(:, selected_first - first + 1:selected_last - first + 1, :)
            workspace%gaussian_cell_gradient(:, selected_first - ao_range(1) + 1:selected_last - ao_range(1) + 1, :, :) = &
               2.0_dp*workspace%phi_cell_gradient(:, selected_first - first + 1:selected_last - first + 1, :, :)
         ELSE
            CALL gaussian_basis_fields_periodic(frame%bases(atom)%gto_basis_set, points, frame%positions(:, atom), &
                                                frame%cell, frame%images, frame%reduced_k, workspace%phi(:, :last - first + 1), &
                                                workspace=workspace%gaussian(atom))
         END IF
         complete(:, selected_first - ao_range(1) + 1:selected_last - ao_range(1) + 1) = &
            2.0_dp*workspace%phi(:, selected_first - first + 1:selected_last - first + 1)
      END DO
      ! All original centers and images contribute, including rows outside the selected AO centers.
      DO other = 1, SIZE(frame%center_atoms)
         atom = frame%center_atoms(other)
         kind = frame%center_kinds(other)
         first = frame%projector_first(other)
         last = frame%projector_last(other)
         IF (derivatives) THEN
            CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, workspace%delta(:, first:last), &
                                            response=workspace%ddelta(:, first:last), points_response=point_response, &
                                            center_response=atom_response(:, atom), cell_response=cell_response, &
                                            reduced_k_response=k_response)
         ELSE IF (full_geometry) THEN
            CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, workspace%delta(:, first:last), &
                                            gradient=workspace%delta_gradient(:, first:last, :), &
                                            cell_gradient=workspace%delta_cell_gradient(:, first:last, :, :))
         ELSE
            CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), &
                                            frame%cell, frame%images, frame%reduced_k, workspace%delta(:, first:last))
         END IF
      END DO
      complete(:, :) = complete - MATMUL(workspace%delta, frame%coefficients(:, ao_range(1):ao_range(2)))
      IF (derivatives) THEN
         complete_response(:, :) = complete_response - &
                                   MATMUL(workspace%ddelta, frame%coefficients(:, ao_range(1):ao_range(2))) - &
                                   MATMUL(workspace%delta, coefficients_response(:, ao_range(1):ao_range(2)))
      END IF
      atom = frame%center_atoms(center)
      kind = frame%center_kinds(center)
      first = frame%projector_first(center)
      last = frame%projector_last(center)
      single_image(:, 1) = shift
      IF (derivatives) THEN
         CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), &
                                         frame%cell, single_image, frame%reduced_k, workspace%single_delta, &
                                         response=workspace%single_ddelta, points_response=point_response, &
                                         center_response=atom_response(:, atom), cell_response=cell_response, &
                                         reduced_k_response=k_response)
         difference_response(:, :) = -MATMUL(workspace%single_ddelta, &
                                             frame%coefficients(first:last, ao_range(1):ao_range(2))) - &
                                     MATMUL(workspace%single_delta, &
                                            coefficients_response(first:last, ao_range(1):ao_range(2)))
      ELSE
         CALL upf_radial_fields_periodic(frame%delta_cache(kind), points, frame%positions(:, atom), &
                                         frame%cell, single_image, frame%reduced_k, workspace%single_delta)
      END IF
      difference(:, :) = -MATMUL(workspace%single_delta, frame%coefficients(first:last, ao_range(1):ao_range(2)))
   END SUBROUTINE residual_fields

END MODULE qs_upf_inverse_hfx

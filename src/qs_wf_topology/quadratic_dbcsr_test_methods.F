!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE quadratic_dbcsr_test_methods
#if defined(__HAS_IEEE_EXCEPTIONS)
   USE ieee_exceptions, ONLY: IEEE_ALL, ieee_get_halting_mode, ieee_set_halting_mode
#endif
   USE kinds, ONLY: dp
   USE localizer_sparse_inertia, ONLY: sparse_inertia_type, &
                                       sparse_metric_solve
   USE message_passing, ONLY: mp_para_env_type
   USE quadratic_pseudospectrum, ONLY: quadratic_operator_type
   USE spectral_localizer_dbcsr, ONLY: localizer_dbcsr_apply, &
                                       localizer_matrix_type

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: quadratic_test_type

   TYPE, EXTENDS(quadratic_operator_type) :: quadratic_test_type
      TYPE(localizer_matrix_type), POINTER :: metric => NULL(), operators(:) => NULL()
      TYPE(sparse_inertia_type), POINTER :: factors => NULL()
      TYPE(mp_para_env_type), POINTER :: para_env => NULL()
      COMPLEX(dp), POINTER :: cholesky(:, :) => NULL()
      LOGICAL :: use_sparse = .FALSE., wrong_adjoint = .FALSE.
   CONTAINS
      PROCEDURE :: apply => test_apply
      PROCEDURE :: adjoint => test_adjoint
      PROCEDURE :: solve => test_solve
   END TYPE quadratic_test_type
CONTAINS
! **************************************************************************************************
!> \brief Apply the metric or a distributed forward operator.
!> \param this Test context
!> \param OPERATOR Zero for metric, positive observable index
!> \param v Input vectors
!> \param y Output vectors
!> \param status Return status
! **************************************************************************************************
   SUBROUTINE test_apply(this, OPERATOR, v, y, status)
      CLASS(quadratic_test_type), INTENT(INOUT)          :: this
      INTEGER, INTENT(IN)                                :: OPERATOR
      COMPLEX(dp), INTENT(IN)                            :: v(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: y(:, :)
      INTEGER, INTENT(OUT)                               :: status

      IF (OPERATOR == 0) THEN
         CALL localizer_dbcsr_apply(this%metric, v, y, this%para_env)
      ELSE
         CALL localizer_dbcsr_apply(this%operators(OPERATOR), v, y, this%para_env)
      END IF
      status = 0
   END SUBROUTINE test_apply
! **************************************************************************************************
!> \brief Apply an independently checked adjoint, or the deliberately incorrect forward operator.
!> \param this Test context
!> \param OPERATOR Observable index
!> \param v Input vectors
!> \param y Adjoint images
!> \param status Return status
! **************************************************************************************************
   SUBROUTINE test_adjoint(this, OPERATOR, v, y, status)
      CLASS(quadratic_test_type), INTENT(INOUT)          :: this
      INTEGER, INTENT(IN)                                :: OPERATOR
      COMPLEX(dp), INTENT(IN)                            :: v(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: y(:, :)
      INTEGER, INTENT(OUT)                               :: status

      CALL localizer_dbcsr_apply(this%operators(OPERATOR), v, y, this%para_env, adjoint=.NOT. this%wrong_adjoint)
      status = 0
   END SUBROUTINE test_adjoint
! **************************************************************************************************
!> \brief Solve the same complex metric with dense or sparse reusable factors.
!> \param this Test context
!> \param v Right hand sides
!> \param y Solutions
!> \param status Return status
! **************************************************************************************************
   SUBROUTINE test_solve(this, v, y, status)
      CLASS(quadratic_test_type), INTENT(INOUT)          :: this
      COMPLEX(dp), INTENT(IN)                            :: v(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: y(:, :)
      INTEGER, INTENT(OUT)                               :: status

      INTEGER                                            :: n
      REAL(dp), ALLOCATABLE                              :: rhs(:, :)
#if defined(__HAS_IEEE_EXCEPTIONS)
      LOGICAL                                            :: halt(SIZE(IEEE_ALL))
#endif

      n = SIZE(v, 1)
      IF (this%use_sparse) THEN
         ALLOCATE (rhs(2*n, SIZE(v, 2)))
         rhs(:n, :) = REAL(v, dp)
         rhs(n + 1:, :) = AIMAG(v)
         CALL sparse_metric_solve(this%factors, rhs, this%para_env, status)
         y = CMPLX(rhs(:n, :), rhs(n + 1:, :), dp)
      ELSE
         y = v
#if defined(__HAS_IEEE_EXCEPTIONS)
         CALL ieee_get_halting_mode(IEEE_ALL, halt)
         CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
         CALL zpotrs('L', n, SIZE(v, 2), this%cholesky, n, y, n, status)
#if defined(__HAS_IEEE_EXCEPTIONS)
         CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif
      END IF
   END SUBROUTINE test_solve
END MODULE quadratic_dbcsr_test_methods

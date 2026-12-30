!> Factors that are kept (Linear System Refactorize = False) fit only a system of the same order. A real system
!> of order 2n and a complex one of order n have the same number of unknowns, so they are easily mixed up. Such a
!> solve has to fail without writing past its arrays, and the factors have to stay usable.
SUBROUTINE OrderChange( Model, Solver, dt, Transient )
  USE DefUtils
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  INTERFACE
    FUNCTION cudss_ffactorize(n,nnz,rows,cols,vals,mtype) RESULT(cudss) BIND(c,NAME="cudss_ffactorize")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INT) :: n, nnz, rows(*), cols(*), mtype
      REAL(C_DOUBLE) :: vals(*)
      INTEGER(C_INTPTR_T) :: cudss
    END FUNCTION cudss_ffactorize
    FUNCTION cudss_zfactorize(n,nnz,rows,cols,vals,mtype) RESULT(cudss) BIND(c,NAME="cudss_zfactorize")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INT) :: n, nnz, rows(*), cols(*), mtype
      COMPLEX(C_DOUBLE_COMPLEX) :: vals(*)
      INTEGER(C_INTPTR_T) :: cudss
    END FUNCTION cudss_zfactorize
    SUBROUTINE cudss_fsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_fsolve")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
      INTEGER(C_INT) :: n, status
      REAL(C_DOUBLE) :: x(*), b(*)
    END SUBROUTINE cudss_fsolve
    SUBROUTINE cudss_zsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_zsolve")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
      INTEGER(C_INT) :: n, status
      COMPLEX(C_DOUBLE_COMPLEX) :: x(*), b(*)
    END SUBROUTINE cudss_zsolve
    SUBROUTINE cudss_ffree(cudss) BIND(c,NAME="cudss_ffree")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
    END SUBROUTINE cudss_ffree
  END INTERFACE

  ! Large enough that the arrays get memory of their own: writing past them is then noticed
  INTEGER(C_INT), PARAMETER :: n = 200000
  INTEGER(C_INTPTR_T) :: real_factors, complex_factors
  INTEGER(C_INT) :: status
  INTEGER(C_INT), ALLOCATABLE :: rows(:), cols(:)
  REAL(C_DOUBLE), ALLOCATABLE :: vals(:), x(:), b(:)
  COMPLEX(C_DOUBLE_COMPLEX), ALLOCATABLE :: zx(:), zb(:)
  INTEGER :: nnz, step

  ALLOCATE( x(2*n), b(2*n), zx(n), zb(n) )

  CALL Tridiagonal( 2*n )
  real_factors = cudss_ffactorize( 2*n, nnz, rows, cols, vals, 0 )
  CALL Tridiagonal( n )
  complex_factors = cudss_zfactorize( n, nnz, rows, cols, CMPLX( vals, 0.5_dp*vals, KIND=dp ), 0 )
  IF ( real_factors == 0 .OR. complex_factors == 0 ) CALL Fatal( 'OrderChange', 'The factorization failed' )

  DO step = 1, 2
    zb = ( 1.0_dp, 0.0_dp )
    zx = ( 0.0_dp, 0.0_dp )
    CALL cudss_zsolve( real_factors, n, zx, zb, status )
    IF ( status /= 0 ) CALL Fatal( 'OrderChange', 'A complex system was solved with real factors of order 2n' )
    b = 1.0_dp
    x = 0.0_dp
    CALL cudss_fsolve( complex_factors, 2*n, x, b, status )
    IF ( status /= 0 ) CALL Fatal( 'OrderChange', 'A real system was solved with complex factors of order n' )

    ! Row sums of the matrix: 2 inside, 3 in the first and the last row
    b = 2.0_dp
    b(1) = 3.0_dp
    b(2*n) = 3.0_dp
    CALL cudss_fsolve( real_factors, 2*n, x, b, status )
    IF ( status /= 1 .OR. .NOT. MAXVAL( ABS( x - 1.0_dp ) ) < 1.0e-12_dp ) &
        CALL Fatal( 'OrderChange', 'The real factors are damaged' )
    zb = ( 2.0_dp, 1.0_dp )
    zb(1) = ( 3.0_dp, 1.5_dp )
    zb(n) = ( 3.0_dp, 1.5_dp )
    CALL cudss_zsolve( complex_factors, n, zx, zb, status )
    IF ( status /= 1 .OR. .NOT. MAXVAL( ABS( zx - 1.0_dp ) ) < 1.0e-12_dp ) &
        CALL Fatal( 'OrderChange', 'The complex factors are damaged' )
  END DO

  CALL cudss_ffree( real_factors )
  CALL cudss_ffree( complex_factors )
  CALL Info( 'OrderChange', 'All steps correct' )

CONTAINS

  !> Tridiagonal matrix of order m with 4 on the diagonal and -1 next to it
  SUBROUTINE Tridiagonal( m )
    INTEGER(C_INT) :: m
    INTEGER :: i, j

    IF ( ALLOCATED( rows ) ) DEALLOCATE( rows, cols, vals )
    ALLOCATE( rows(m+1), cols(3*m-2), vals(3*m-2) )
    nnz = 0
    rows(1) = 1
    DO i = 1, m
      DO j = MAX( i-1, 1 ), MIN( i+1, m )
        nnz = nnz + 1
        cols(nnz) = j
        vals(nnz) = MERGE( 4.0_dp, -1.0_dp, j == i )
      END DO
      rows(i+1) = nnz + 1
    END DO
  END SUBROUTINE Tridiagonal
END SUBROUTINE OrderChange

!> Solves tridiagonal systems with the same pattern with cuDSS, first on two processes and then twice on all of
!> them. The saved analysis belongs to a number of processes: it must not be used when that number changes.
SUBROUTINE RankChange( Model, Solver, dt, Transient )
  USE DefUtils
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  INTERFACE
    SUBROUTINE cudss_dfactorize_par(cudss,nglob,nnz_glob,nloc,nnzloc,first_row,last_row, &
        rows,cols,vals,mtype,reuse_pivoting,fcomm) BIND(c,NAME="cudss_dfactorize_par")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
      INTEGER(C_INT) :: nglob, nnz_glob, nloc, nnzloc, first_row, last_row
      INTEGER(C_INT) :: rows(*), cols(*), mtype, reuse_pivoting, fcomm
      REAL(C_DOUBLE) :: vals(*)
    END SUBROUTINE cudss_dfactorize_par
    SUBROUTINE cudss_fsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_fsolve")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
      INTEGER(C_INT) :: n, status
      REAL(C_DOUBLE) :: x(*), b(*)
    END SUBROUTINE cudss_fsolve
    SUBROUTINE cudss_ffree(cudss) BIND(c,NAME="cudss_ffree")
      USE, INTRINSIC :: ISO_C_BINDING
      INTEGER(C_INTPTR_T) :: cudss
    END SUBROUTINE cudss_ffree
  END INTERFACE

  INTEGER, PARAMETER :: n = 2000
  INTEGER(C_INTPTR_T) :: handle
  INTEGER(C_INT) :: nloc, nnz, first, last, comm, status
  INTEGER :: step, procs, me, two, color, i, j, row, ierr
  INTEGER(C_INT), ALLOCATABLE :: rows(:), cols(:)
  REAL(C_DOUBLE), ALLOCATABLE :: vals(:), x(:), b(:)
  REAL(KIND=dp) :: err

  me = ParEnv % MyPE
  color = MERGE( 0, 1, me < 2 )
  CALL MPI_COMM_SPLIT( ELMER_COMM_WORLD, color, me, two, ierr )

  handle = 0
  DO step = 1, 3
    procs = MERGE( 2, ParEnv % PEs, step == 1 )
    comm  = MERGE( two, ELMER_COMM_WORLD, step == 1 )
    err = 0.0_dp
    IF ( me < procs ) THEN
      first = n * me / procs
      last  = n * ( me + 1 ) / procs - 1
      nloc  = last - first + 1
      ALLOCATE( rows(nloc+1), cols(3*nloc), vals(3*nloc), x(nloc), b(nloc) )
      b = 0; x = 0; nnz = 0; rows(1) = 1
      DO i = 1, nloc
        row = first + i
        DO j = MAX( row-1, 1 ), MIN( row+1, n )
          nnz = nnz + 1
          cols(nnz) = j
          vals(nnz) = MERGE( 3.0_dp + step, -1.0_dp, j == row )
          b(i) = b(i) + vals(nnz) * SIN( 1.0_dp * j )
        END DO
        rows(i+1) = nnz + 1
      END DO
      CALL cudss_dfactorize_par( handle, n, 3*n-2, nloc, nnz, first, last, rows, cols, vals, 0, 0, comm )
      CALL cudss_fsolve( handle, nloc, x, b, status )
      IF ( status /= 1 ) CALL Fatal( 'RankChange', 'cuDSS failed in step '//I2S(step) )
      err = MAXVAL( ABS( x - [( SIN( 1.0_dp * ( first + i ) ), i = 1, nloc )] ) )
      DEALLOCATE( rows, cols, vals, x, b )
    END IF
    err = ParallelReduction( err, 2 )
    WRITE( Message, * ) 'Step ', step, ' on ', procs, ' processes, error ', err
    CALL Info( 'RankChange', Message )
    IF ( .NOT. err < 1.0e-12_dp ) CALL Fatal( 'RankChange', 'Wrong solution in step '//I2S(step) )
  END DO
  CALL cudss_ffree( handle )
  CALL MPI_COMM_FREE( two, ierr )
  CALL Info( 'RankChange', 'All steps correct' )
END SUBROUTINE RankChange

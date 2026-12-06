! Signed check of Im(v_component(2)) against 'Reference Im V2' of the solver
! section. The reference norm of SaveScalars compares magnitudes, so it would
! not see a sign flip of equal size.
SUBROUTINE CheckSense(Model, Solver, dt, Transient)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient, Found
  REAL(KIND=dp) :: vim, ref, tol, err

  vim = GetConstReal(Model % Simulation, 'res: v_component(2) im', Found)
  IF (.NOT. Found) CALL Fatal('CheckSense', 'res: v_component(2) im missing')
  ref = GetConstReal(GetSolverParams(), 'Reference Im V2', Found)
  IF (.NOT. Found) CALL Fatal('CheckSense', 'Reference Im V2 missing')
  tol = GetConstReal(GetSolverParams(), 'Reference Tolerance', Found)
  IF (.NOT. Found) tol = 1.e-4_dp

  err = (vim - ref) / ABS(ref)
  WRITE(Message,'(A,2ES22.12,A,ES12.4)') 'Im(v_component(2)), reference: ', vim, ref, &
      ', signed relative error: ', err
  CALL Info('CheckSense', Message, Level=1)
  ! Written so that a NaN fails too.
  IF (.NOT. (ABS(err) <= tol)) &
      CALL Fatal('CheckSense', 'Im(v_component(2)) has the wrong sign or is off its reference')
END SUBROUTINE CheckSense

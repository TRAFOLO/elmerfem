include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 wire)
IF(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 wire -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
ENDIF()
RUN_ELMER_EXPECT(SIF stop.sif EXIT NONZERO
  MATCH "ERROR:: CUDSS_SolveSystem: NOT CONVERGED: the cuDSS solution is not accurate"
  NOMATCH "ELMER SOLVER FINISHED")
RUN_ELMER_EXPECT(SIF warn.sif EXIT ZERO
  MATCH "WARNING:: CUDSS_SolveSystem: NOT CONVERGED: the cuDSS solution is not accurate")
RUN_ELMER_EXPECT(SIF limits.sif EXIT ZERO
  MATCH "PASSED all"
  NOMATCH "NOT CONVERGED")
RUN_ELMER_EXPECT(SIF unscaled.sif EXIT ZERO
  MATCH "PASSED all"
  NOMATCH "NOT CONVERGED")
RUN_ELMER_TEST()

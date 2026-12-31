include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 chain)

RUN_ELMER_EXPECT(SIF unsymmetric.sif EXIT ZERO
  MATCH "PASSED all 1 tests!" "it is not symmetric: treating it as general")
RUN_ELMER_EXPECT(SIF singular.sif EXIT NONZERO
  MATCH "ERROR:: CUDSS_SolveSystem: NOT CONVERGED: the cuDSS solution is not accurate"
  NOMATCH "ELMER SOLVER FINISHED")
RUN_ELMER_EXPECT(SIF chain.sif EXIT ZERO MATCH "PASSED all 1 tests!")
RUN_ELMER_EXPECT(SIF case.sif EXIT ZERO MATCH "PASSED all 1 tests!" NOMATCH "treating it as general")
RUN_ELMER_TEST()

include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 strip)
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 strip -partition 3 1 1)

# The norm from MUMPS after the last time step
RUN_ELMER_EXPECT(SIF first.sif EXIT ZERO MATCH "NRM,RELC[)]: [(] +0[.]84968371 " "ELMER SOLVER FINISHED")
RUN_ELMER_EXPECT(SIF gap.sif EXIT ZERO MATCH "PASSED all 1 tests!")
RUN_ELMER_EXPECT(SIF complex.sif EXIT ZERO MATCH "PASSED all 1 tests!"
  MATCH_ONCE "CUDSS: n=[0-9]+ nnz=[0-9]+ complex")
RUN_ELMER_TEST()

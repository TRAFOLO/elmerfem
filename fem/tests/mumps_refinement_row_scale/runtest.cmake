include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)
RUN_ELMER_EXPECT(EXIT ZERO
  MATCH_ONCE "MumpsRowScaleTest: all row scale checks passed"
  MATCH_ONCE "WARNING:: MumpsRowScaleTest: MUMPS iterative refinement diverging at a componentwise backward error")

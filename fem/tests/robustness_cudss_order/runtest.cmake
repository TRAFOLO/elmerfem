include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)

RUN_ELMER_EXPECT(SIF case.sif EXIT ZERO MATCH "OrderChange: All steps correct")

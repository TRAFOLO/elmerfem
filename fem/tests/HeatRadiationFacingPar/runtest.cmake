include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 plates -partition 2 1 1)
RUN_ELMER_TEST()

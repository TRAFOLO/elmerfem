include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rings)
file(MAKE_DIRECTORY rings/dat)
RUN_ELMER_TEST()

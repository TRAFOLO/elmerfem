include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 cavity.grd)
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 cavity -partition 2 1 1)
RUN_ELMER_TEST()

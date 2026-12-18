include(test_macros)

execute_process(COMMAND ${ELMERGRID_BIN} 1 2 flyback)
IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 flyback -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
ENDIF()

RUN_ELMER_TEST()

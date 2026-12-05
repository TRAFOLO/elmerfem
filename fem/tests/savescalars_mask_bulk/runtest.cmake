include(test_macros)

# Split in y so that each partition contains all three masked regions.
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rectangles.grd -partition 1 ${MPIEXEC_NTASKS} 1
                RESULT_VARIABLE grid_result)
if(NOT grid_result EQUAL 0)
  message(FATAL_ERROR "ElmerGrid failed: ${grid_result}")
endif()

RUN_ELMER_TEST()

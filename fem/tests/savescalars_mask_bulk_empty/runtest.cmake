include(test_macros)

# Split at x = 3: bodies 1 and 2 are in one partition, body 3 in the other.
# Each selected mask therefore has no bulk elements in one of the two partitions.
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rectangles.grd -partition 2 1 1
                RESULT_VARIABLE grid_result)
if(NOT grid_result EQUAL 0)
  message(FATAL_ERROR "ElmerGrid failed: ${grid_result}")
endif()

RUN_ELMER_TEST()

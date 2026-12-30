IF(HAVE_CUDSS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  file(COPY square.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMERTEST_MODULE(robustness_cudss_order OrderChange OrderChange.F90)
  ADD_ELMER_TEST(robustness_cudss_order LABELS robustness cudss)
ENDIF()

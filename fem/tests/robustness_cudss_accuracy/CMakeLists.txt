IF(HAVE_CUDSS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  CONFIGURE_FILE(limits.sif limits.sif COPYONLY)
  CONFIGURE_FILE(unscaled.sif unscaled.sif COPYONLY)
  CONFIGURE_FILE(stop.sif stop.sif COPYONLY)
  CONFIGURE_FILE(warn.sif warn.sif COPYONLY)
  file(COPY ELMERSOLVER_STARTINFO wire.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(robustness_cudss_accuracy NPROCS 1 2 LABELS robustness cudss whitney)
ENDIF()

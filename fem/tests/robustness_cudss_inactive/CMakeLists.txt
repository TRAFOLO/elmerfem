IF(HAVE_CUDSS AND WITH_MPI)
  INCLUDE(test_macros)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  CONFIGURE_FILE(first.sif first.sif COPYONLY)
  CONFIGURE_FILE(gap.sif gap.sif COPYONLY)
  CONFIGURE_FILE(complex.sif complex.sif COPYONLY)
  file(COPY ELMERSOLVER_STARTINFO strip.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(robustness_cudss_inactive NPROCS 3 LABELS robustness cudss)
ENDIF()

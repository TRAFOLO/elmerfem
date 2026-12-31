IF(HAVE_CUDSS)
  INCLUDE(test_macros)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  CONFIGURE_FILE(unsymmetric.sif unsymmetric.sif COPYONLY)
  CONFIGURE_FILE(singular.sif singular.sif COPYONLY)
  CONFIGURE_FILE(chain.sif chain.sif COPYONLY)
  file(COPY ELMERSOLVER_STARTINFO square.grd chain.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(robustness_cudss_matrix LABELS robustness cudss)
ENDIF()

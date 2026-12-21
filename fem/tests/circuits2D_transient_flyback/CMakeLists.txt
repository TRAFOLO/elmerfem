IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(sif/flyback.sif sif/flyback.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO flyback.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
  file(COPY sif/flyback_circuit.definitions DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")

  ADD_ELMER_TEST(circuits2D_transient_flyback NPROCS 1 4
    LABELS 2D circuits transient mgdyn switch diode mumps)
ENDIF()

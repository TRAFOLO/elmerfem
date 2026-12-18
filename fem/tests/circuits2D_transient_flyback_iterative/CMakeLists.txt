IF(HAVE_UMFPACK OR HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(sif/flyback_iterative.sif sif/flyback_iterative.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_flyback/flyback.grd" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
  file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_flyback/sif/flyback_circuit.definitions" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")

  ADD_ELMER_TEST(circuits2D_transient_flyback_iterative NPROCS 1 4
    LABELS 2D circuits transient mgdyn switch diode iterative)
ENDIF()

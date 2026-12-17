IF(HAVE_UMFPACK OR HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(sif/diode_iterative.sif sif/diode_iterative.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
  file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_diode_rectifier/sif/diode_rectifier_circuit.definitions" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")
  file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_nonlinear_resistor/1381" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")

  ADD_ELMER_TEST(circuits2D_transient_diode_iterative LABELS 2D circuits transient mgdyn diode iterative)
ENDIF()

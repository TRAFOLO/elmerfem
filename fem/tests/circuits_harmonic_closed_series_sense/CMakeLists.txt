IF(HAVE_UMFPACK OR HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)
  ADD_ELMERTEST_MODULE(circuits_harmonic_closed_series_sense CheckSense CheckSense.F90)

  CONFIGURE_FILE(sif/sense.sif sif/sense.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO rings.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
  file(COPY sif/sense-circuits.definitions DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")

  ADD_ELMER_TEST(circuits_harmonic_closed_series_sense LABELS circuits harmonic 3D mgdyn whitney)
ENDIF()

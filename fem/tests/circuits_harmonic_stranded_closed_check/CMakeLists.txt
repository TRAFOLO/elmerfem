IF(HAVE_UMFPACK OR HAVE_MUMPS)
  INCLUDE(test_macros)
  SET(SENSE ${CMAKE_CURRENT_SOURCE_DIR}/../circuits_harmonic_closed_series_sense)
  file(COPY ${SENSE}/rings.grd square.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
  file(COPY sif/model.inc sif/ring-circuits.definitions sif/normal_10.sif sif/normal_90.sif
    sif/area_3.sif sif/square_jump.sif DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")

  ADD_ELMER_TEST(circuits_harmonic_stranded_closed_check LABELS circuits harmonic 3D mgdyn whitney stranded)
ENDIF()

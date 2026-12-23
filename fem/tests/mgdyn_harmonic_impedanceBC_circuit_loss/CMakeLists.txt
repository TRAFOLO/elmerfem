IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(loss.sif loss.sif COPYONLY)
  CONFIGURE_FILE(factor.sif factor.sif COPYONLY)
  CONFIGURE_FILE(windings.sif windings.sif COPYONLY)
  CONFIGURE_FILE(bulk.sif bulk.sif COPYONLY)
  CONFIGURE_FILE(heat.sif heat.sif COPYONLY)
  CONFIGURE_FILE(varying.sif varying.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO coax.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(mgdyn_harmonic_impedanceBC_circuit_loss NPROCS 1 4 LABELS circuits harmonic 3D mgdyn whitney)
ENDIF()

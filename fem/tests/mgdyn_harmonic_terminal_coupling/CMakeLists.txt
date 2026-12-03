IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(coax.sif coax.sif COPYONLY)
  CONFIGURE_FILE(series.sif series.sif COPYONLY)
  CONFIGURE_FILE(auto.sif auto.sif COPYONLY)
  CONFIGURE_FILE(floating.sif floating.sif COPYONLY)
  CONFIGURE_FILE(pinned.sif pinned.sif COPYONLY)
  CONFIGURE_FILE(iterative.sif iterative.sif COPYONLY)
  CONFIGURE_FILE(nullpivot.sif nullpivot.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO coax.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(mgdyn_harmonic_terminal_coupling NPROCS 1 4 LABELS circuits harmonic 3D mgdyn whitney)
ENDIF()

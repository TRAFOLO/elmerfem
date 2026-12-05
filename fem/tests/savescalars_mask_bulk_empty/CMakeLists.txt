IF(WITH_MPI)
  INCLUDE(test_macros)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  FILE(COPY ELMERSOLVER_STARTINFO rectangles.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(savescalars_mask_bulk_empty NPROCS 2 LABELS quick matc)
ENDIF()

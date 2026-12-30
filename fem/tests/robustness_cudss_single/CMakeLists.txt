IF(HAVE_CUDSS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  FOREACH(_sif wire_model torus_model torus_dc_model real complex switch_real switch_complex dc_auto ac_auto unknown)
    CONFIGURE_FILE(${_sif}.sif ${_sif}.sif COPYONLY)
  ENDFOREACH()
  # The mesh of mgdyn_torus
  file(COPY wire.grd ${CMAKE_CURRENT_SOURCE_DIR}/../mgdyn_torus/torus2 DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(robustness_cudss_single NPROCS 1 2 LABELS robustness cudss whitney)
ENDIF()

INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)
CONFIGURE_FILE(modeldata.sif modeldata.sif COPYONLY)

# The mesh of mgdyn_airgap_force
file(COPY ELMERSOLVER_STARTINFO ${CMAKE_CURRENT_SOURCE_DIR}/../mgdyn_airgap_force/umagnet DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(mgdyn_airgap_coenergy NPROCS 1 2 LABELS whitney)

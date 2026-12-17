INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)

# The rings are those of CoilSolverTwoLoops.
file(COPY ELMERSOLVER_STARTINFO "${CMAKE_CURRENT_SOURCE_DIR}/../CoilSolverTwoLoops/Loop.msh"
  DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(CoilSolverSolidLitz NPROCS 1 2 4)

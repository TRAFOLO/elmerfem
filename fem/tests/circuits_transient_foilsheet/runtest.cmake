include(test_macros)
RUN_ELMER_TEST()
# DEV-1724: Save Circuit Dofs = True adds the winding dofs next to the component voltage.
FILE(READ 6479/dat/6479.dat.names NAMES)
IF(NOT NAMES MATCHES "v_component\\(1\\) dof 1" OR NOT NAMES MATCHES "v_component\\(1\\)\n")
  MESSAGE(FATAL_ERROR "Test failed: winding dofs or v_component(1) missing from the scalars")
ENDIF()

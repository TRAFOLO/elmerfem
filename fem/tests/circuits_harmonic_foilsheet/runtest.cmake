include(test_macros)
RUN_ELMER_TEST()
# DEV-1724: by default the scalars hold the component voltage but none of the winding dofs.
FILE(READ 6459/dat/6459.dat.names NAMES)
IF(NAMES MATCHES " dof " OR NOT NAMES MATCHES "v_component\\(1\\) re")
  MESSAGE(FATAL_ERROR "Test failed: winding dofs saved by default, or v_component(1) missing")
ENDIF()

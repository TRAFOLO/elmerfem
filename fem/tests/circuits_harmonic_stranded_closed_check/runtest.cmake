include(test_macros)
# Check of the current of a closed stranded coil (DEV-1708,
# CheckClosedStrandedCurrent): a stale "Coil Normal" and a wrong "Electrode
# Area" must stop in Circuits_Init with the check's Fatal; a normal 10 degrees
# off must pass the check (ampere-turns per turn through each cut near 1) and
# run on. Each stop asserts its own message: area_3 the window message (T 0.33,
# no jump), square_jump the jump message with both T inside the window (the
# jump rule alone stops it), normal_90 the jump message (T 0.51 and 0.49 are
# outside the window as well; the jump is reported first).
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rings)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)
SET(FAILED_CASES "")

MACRO(EXPECT_FATAL case text)
  EXECUTE_ELMER_SOLVER(sif/${case}.sif)
  FILE(READ "sif/${case}.sif-stdout.log" CASE_OUT)
  STRING(FIND "${CASE_OUT}" "ERROR:: Circuits_Init: Component 1 closed stranded coil carries" POS_ERR)
  STRING(FIND "${CASE_OUT}" "${text}" POS_TEXT)
  IF(POS_ERR EQUAL -1 OR POS_TEXT EQUAL -1)
    LIST(APPEND FAILED_CASES ${case})
  ENDIF()
ENDMACRO()

MACRO(EXPECT_RUN case)
  EXECUTE_ELMER_SOLVER(sif/${case}.sif)
  FILE(READ "sif/${case}.sif-stdout.log" CASE_OUT)
  STRING(FIND "${CASE_OUT}" "ERROR::" POS_ERR)
  STRING(FIND "${CASE_OUT}" "closed stranded coil ampere-turns per turn through the two cuts" POS_CHECK)
  STRING(FIND "${CASE_OUT}" "ALL DONE" POS_DONE)
  IF(NOT POS_ERR EQUAL -1 OR POS_CHECK EQUAL -1 OR POS_DONE EQUAL -1)
    LIST(APPEND FAILED_CASES ${case})
  ENDIF()
ENDMACRO()

EXPECT_RUN(normal_10)
SET(WINDOW_TEXT "expected near 1. Its direction field")
SET(JUMP_TEXT "change by half the loop or more over")
EXPECT_FATAL(normal_90 "${JUMP_TEXT}")
EXPECT_FATAL(area_3 "${WINDOW_TEXT}")
EXPECT_FATAL(square_jump "${JUMP_TEXT}")

IF(FAILED_CASES)
  MESSAGE(FATAL_ERROR "Test failed: ${FAILED_CASES}")
ELSE()
  FILE(WRITE "TEST.PASSED" "1")
ENDIF()

include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 wire)
IF(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 wire -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 torus2 -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
ENDIF()

# Every factorization logs its precision after the kind of the system: "real, single" or "complex, double"
SET(SINGLE "CUDSS: n=[0-9]+ nnz=[0-9]+ [a-z]+, single")
SET(DOUBLE "CUDSS: n=[0-9]+ nnz=[0-9]+ [a-z]+, double")

# Single precision reaches the reference values without the factors in double
RUN_ELMER_EXPECT(SIF real.sif EXIT ZERO MATCH "PASSED all 1 tests!" "${SINGLE}" NOMATCH "${DOUBLE}")
RUN_ELMER_EXPECT(SIF complex.sif EXIT ZERO MATCH "PASSED all 4 tests!" "${SINGLE}" NOMATCH "${DOUBLE}")

# One solve with the single factors is not enough: the run continues in double. switch_real solves
# the system twice, and the second time must not try single again.
RUN_ELMER_EXPECT(SIF switch_real.sif EXIT ZERO MATCH "PASSED all 1 tests!" "${DOUBLE}" MATCH_ONCE "${SINGLE}")
RUN_ELMER_EXPECT(SIF switch_complex.sif EXIT ZERO MATCH "PASSED all 4 tests!" "${DOUBLE}" MATCH_ONCE "${SINGLE}")

# "auto" takes single for a complex system without imaginary parts, and double for one with them
RUN_ELMER_EXPECT(SIF dc_auto.sif EXIT ZERO MATCH "PASSED all 1 tests!" "${SINGLE}" NOMATCH "${DOUBLE}")
RUN_ELMER_EXPECT(SIF ac_auto.sif EXIT ZERO MATCH "PASSED all 4 tests!" "${DOUBLE}" NOMATCH "${SINGLE}")

RUN_ELMER_EXPECT(SIF unknown.sif EXIT NONZERO MATCH "ERROR::[^\n]*cuDSS Precision" NOMATCH "ELMER SOLVER FINISHED")

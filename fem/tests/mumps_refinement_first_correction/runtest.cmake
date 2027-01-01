include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 bar -nooverwrite)
IF(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 bar -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
ENDIF()
RUN_ELMER_EXPECT(SIF slow.sif EXIT ZERO
  MATCH_ONCE "MUMPS iterative refinement: 20 corrections, componentwise backward error [^(]*[(]iteration limit[)]"
  MATCH "WARNING:: MumpsRefineSolution: MUMPS iterative refinement iteration limit at a componentwise backward error")
RUN_ELMER_EXPECT(SIF case.sif EXIT ZERO
  MATCH_ONCE "MUMPS iterative refinement: [0-9]+ corrections, componentwise backward error [^(]*[(]converged[)]"
  NOMATCH "WARNING:: MumpsRefineSolution")
RUN_ELMER_TEST()

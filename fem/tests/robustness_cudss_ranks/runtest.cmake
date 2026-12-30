include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 square -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)

# Two processes, then four, then four again: only the last system may use the saved analysis
RUN_ELMER_EXPECT(SIF case.sif EXIT ZERO MATCH "RankChange: All steps correct" MATCH_ONCE "factorization only")

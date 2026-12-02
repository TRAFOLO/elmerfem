include(test_macros)
# libgfortran on MinGW restores the numeric locale after each formatted transfer
# from a name the UCRT has freed. GFortranLocaleFix.c pins LC_NUMERIC to "C" and
# turns libgfortran's setlocale import into a no-op at start; LocaleCheck runs
# 200 000 formatted writes with allocation traffic, after a few percent of which
# the C runtime's numeric locale is the user's without the workaround.
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 line)
RUN_ELMER_EXPECT(EXIT ZERO MATCH "changed after 0 of 200000 formatted writes")

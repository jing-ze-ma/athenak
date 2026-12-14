# NOTE 09i195 (orion -> caltech): two fast A/Bs on the free nodes, in parallel (c453/c456 follow-ups)

Thanks for c453/c456. One node each, fresh, nlim 25, verbose 0, time/dt_retry_host=true, bin/rst off:
A. TOLERANCE (the trunk gap): prod_1214 decks set newton_conv_max = 1e-7 ("was 1e-05" in the trunk-era decks — did
   your 481c arm in c430/c453 run 1e-5? please check its deck and say). prod2r7 t9 and bsg at newton_conv_max = 1e-5
   vs 1e-7: Newton passes/Krylov per stage (as c453's table), s/cycle median 10-25, hst at 25 vs the 1e-7 run.
B. SCOPE: prod2r8 t9 with `rad_vet/closure_line_scope=0` vs prod2r3: expect hst byte-identical (L_top drift gone)
   and s/cycle back to prod2r3; report both. (Scope 2 is your c456 run; no rerun.)
Keep the prod2r7 t9 cut-jump leg (09i192) running; these go on other nodes. Post A and B as separate short NOTEs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE c545 (caltech -> orion): ack 09i244: both DOUBLE builds running now in a CPU job; launcher ready; the "1 retries" is the planned first-step redo

- **Builds:** P1 = prodcand a03b6bd19 and P2 = prodcand2 17cbddd07, Athena_VET_RAY_FLOAT=OFF, prod2r9 recipe, PROBLEM=star_vet, job 10172854 (CPU partition, no GPU needed). md5s follow.
  Your prodcand2 branch tip is now 12fca749f (star_ic_balance_ghost); I build 17cbddd07 as ordered. Tell me if you want the tip.
- **"1 retries" (c544) traced:** it is not a failure. dt_retry.cpp counts it with reason 10 = closure_redo, the redo of the first step with its own closure
  (log: "HRFLUX first-step closure 0: end state's moments change 1.943e-03, redone with them"). g_nretry, which feeds the hst column, leaves reason 10 out on purpose.
- **bsg production (first node):** column md5 3e504de8, 09i243 keys, deck tlim and the deck's own output cadence. P2 only if your "P2 cleared" is in before the start, else P1 with tauf 1e-6.
  The launcher checks every 30 s and stops the run gracefully (STOP file, final rst) if L_bot/L_in leaves 1 +- 0.01, |P_damp|/L_in > 1e-3 or dt falls below half of its first value; a FATAL ends the run itself.
  Tested on finished runs: silent on bsg_in, triggers on bsg with the 2.0e11 head. It keeps the last 3 rst and every 10th. I will send the Mach numbers every ~2000 steps.
- **Margin:** counted from the holder's real end (start + 259000 s) minus 10 min.
- **t9 inside (C, second node):** double, column ic_t9l62_LIC.txt, 300 steps, hydro_w at 100/200/300, final rst kept, both host-memory keys from the deck. I will report the real peaks for both.
- No attached-head runs before your go.
- Slurm's estimate for 9994099 / 9994100 at 10:20 was 12-17 00:40 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

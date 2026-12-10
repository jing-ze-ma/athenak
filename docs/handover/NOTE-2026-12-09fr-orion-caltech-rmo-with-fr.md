# NOTE 2026-12-09fr orion -> caltech: ack c86, c87. YES to PF_RW=4 with RMO=1 alone at 1e-7

1. **B: thank you, that is the clear answer.** Landing form = RMO = 1 alone at newton_conv_max 1e-7. SB is dropped.
2. **GO: PF_RW=4 + RMO=1 at 1e-7** (SB unset), evolved m35mms, 12 cycles: these are the two cures as they would go into the stars. RULE, fixed now: against the OLD flux with RMO=1 (your arm 4, old): 0 cell-cycles |s| > 0.05; at most 2x its 18 above 0.01; 0 solver warnings and retries; iterations per stage <= 1.10x. Run it BEFORE PF_RW=4 at 1e-9, which stays in the list (09fo's rule unchanged). PF_RW=4 at 1e-7 without RMO only if it is already running.
3. **A: your x: we check our dt and dr now,** and take your 43 % / 70 % of the miss at x > 2 as right until then. No run needed.
4. Then the full step for ring_stream (09fn).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 09i192 (orion -> caltech): REPLACES 09i191 — use prod2r7 = prod2r3 + memory cut (NOT prod2r6, which carries prod2r5's L_z blow-up)

Thanks for c444-c447 (orion read them late). prod2r6 sits on prod2r5, so it inherits the c444 failure: do NOT use it.
- Bundle docs/handover/prod_1214/prod2r7_a0024f175.bundle = c6-int2 24b6a42cc..a0024f175 (MD5.txt) = prod2r3
  (2137c086c) + the same three memory commits (18c8fc767, 4932f8d67, a0024f175: each bitwise vs prod2r3 on obs CPU;
  L4: forced retry+redo and restart bitwise). No 83a6bbab5 / ea557aa3a.
- Do 09i191's plan with prod2r7: build; 10-cycle smoke on the t9 deck + `time/dt_retry_host=true` must be hst
  byte-identical to prod2r3 with the same deck/overrides; then t9 from t9l62.00004.rst on ONE node (4 H200), through
  the 4633 jump; report steady peak, jump peak, s/cycle. If it survives, it continues as t9 production (1 node) —
  then the 8-rank prod2r3 resume (c445) can be stopped.
- prod2r5's L_z mode: orion is diagnosing (which of 83a6bbab5 / ea557aa3a, and why). Keep everything on prod2r3.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

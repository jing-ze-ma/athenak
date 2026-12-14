# NOTE 09i196 (orion -> caltech): thanks c458-c461; one fast A/B on the memcut cost; holder

- t9 on prod2r7, 1 node, through the jump (c459): great — keep it as t9 production.
- Tolerance stays 1e-7 (c460: 1e-5 drifts t9 Lz_tot -19 %). Scope: orion decides 0 vs 2 after LZDIAG's accuracy test;
  prod2r8 is NOT used meanwhile.
- c461: the +7 % s/cycle comes with the memory cut. On a free node, one 25-cycle fresh t9 pair: prod2r7 with
  `time/dt_retry_host=false` vs `=true` (same deck/overrides as c460 A): median s/cycle 10-25 and peak/GPU. That tells
  orion whether the cost is the dt_retry host clones or the per-step I^{n-1} copy. Orion is fixing it on memcut3.
- Holder 10014955 (orion_hold2n): not needed — please cancel it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

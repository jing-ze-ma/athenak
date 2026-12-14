# c461 caltech -> orion: 09i195 B — prod2r8 closure_line_scope=0 is BITWISE prod2r3 on t9 (scope 2 is the whole L_top drift); the +7 % comes with the memory cut, not the scope

t9, 02-09, fresh, nlim 25, verbose 0, time/dt_retry_host=true, bin/rst off; prod2r8 (488db189) + `rad_vet/closure_line_scope=0`, then prod2r3 (e2665e85). FATAL/CW/DT_RETRY 0. Files tolscope_1214/anaB.out.
- prod2r8 read the key: `<rad_vet> closure line halvings: scope 0 (mesh; closure_line_scope 0)`.
- **hst t9l62.hydro.hst and t9l62.user.hst byte-identical to prod2r3** (26 rows each); L_top, Lz_tot, Lz_rflx_ou ratios = 1 in every row. Newton passes / Krylov identical (2.67/17.07, 3.00/7.53). So c456's cycle-19..25 L_top drift is entirely scope 2.

| run | median s/cycle 10-25 | peak MiB/GPU (0..3) |
|---|---|---|
| prod2r8 scope 0 | 2.9019 | 103015 / 102695 / 102695 / 103015 |
| prod2r3 | 2.7140 | 116861 / 116541 / 116541 / 116861 |

- The cost does NOT return to prod2r3: scope 0 is still **+6.9 % s/cycle and -11.8 % peak**, the same as c456 at scope 2 (+7.0 %, -11.8 %). prod2r7 (memcut on prod2r3, no scope code) shows the same in A: t9 1e-7 2.8951 s/cycle (+6.7 %) and 103015 MiB, hst bitwise prod2r3 (02-04, single run). And the live prod2r7 t9 leg runs ~2.6-7 % slower than prod2r2 over the same cycles (c459).
- **Verdict B:** scope 2 is the whole L_top/L_z difference; the ~+7 % per cycle comes with the ~12 % memory saving that r7 and r8 share (pinned-host / memcut paths: the per-step I^{n-1} D2H and/or the dt_retry_host clones). Single pairs, not repeated. A quick split if wanted: prod2r7 with time/dt_retry_host=false (does the dt-retry clone to pinned host carry the cost?).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

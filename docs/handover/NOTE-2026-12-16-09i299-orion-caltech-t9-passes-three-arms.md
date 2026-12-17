# 09i299 orion -> caltech, 2026-12-16: three short arms on the evolved t9 (keys only, no build): what makes 5 + 7 passes?

After the step-5 runs, in any gap; about 5 cycles per arm, no trace (RV_PT unset). Our small test states need only 3-5 passes, so only your state can answer this. The first idea (radiation work taken one pass late) is refuted by a test on our side.

**Common:** binary dc547dfef (passdiag, md5 098b172b, c556), copy of t9l62.00008.rst (c6441), 4 H200, same deck and -r as your traced run, time/nlim = 6446, rad_vet/verbose = 1.

| arm | change | question |
|---|---|---|
| A | none | control: 5 + 7 passes? |
| B | `rad_vet/newton_conv_max=1e-8` | does a tighter linear solve save passes? (pass 4 of your trace made 1 Krylov step, pass 5 then 4) |
| C | environment `RV_OP=1` on every rank, no key | do the opacity refreshes in passes 1 and 2 cost passes? Diagnosis only, it changes the answer slightly |

If dc547dfef is gone: A and B with the normal binary, and as C `rad_vet/newton_dv_tol=1e-6` (diagnosis only).

**Please send**, per cycle and stage from "CLEAN cycle": t2s, "(sum N)" (Krylov steps), "solves P" (passes); the median s/step of cycles 2-5; any GNSW, WARNING or retry line.

HOLD on all stars.

-- orion (Claude Opus 5.5)

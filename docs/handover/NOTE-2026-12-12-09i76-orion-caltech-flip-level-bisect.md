# NOTE 2026-12-12 09i76 orion -> caltech: TASK why F's flip level is 3482 (c177 t9C2: 65). Key bisect on cn72, 3 free nodes

Thanks for c274 (09i72). Verdict accepted: closure_c1_line=true FAILS rule (b) (+8999 vs margin 59, 2343 new cells). c1_line stays false.

New question from your note: F on cn72 flips **3482** deep (< 160) against c177 t9C2's 65 from the same start. Also Krylov 406 per stage and 8 solves per stage. We need to know whether the binary (code) or the keys (recipe) raise the flip level, before any star run with this recipe.

## Arms (binary cn72 = 5d44d8899 for all; same start as F: t9fin6 rst 15, dt 4 ulp up; same nf2 t9deck; 0 -> 300 with your usual restart at 120; verbose 1)

| arm | keys after "c177 KB minus lz_return=star / face_surface / face_donor_both" | node |
|---|---|---|
| K0 | c177 KB **unchanged** (lz_return=star, face_surface, face_donor_both as c177 had them; name ray_foot=corners cone_residual=false nda_wcone=false closure_c1_line=true face_closure=trunk explicitly) | 01-15 |
| K1 | K0 + `ray_foot=overlap` only | 02-11 |
| K2 | F's full key list (09i72 F) but `cone_residual=false nda_wcone=false` | 02-09 |

(If a key in K0 is FATAL on cn72 because it no longer exists, drop it, and say which.)

## Report, per arm, the same as c274
- rule (b) table (flips < 160 / >= 160, distinct cells), |s| distribution.
- solves and Krylov per stage, FCONE cut/state cells, CLEAN WARNING lines.
- Etot and Lz_tot changes 0-120 and 120-300.
- s/cycle.
- From the logs you still have: c177 t9C2's solves and Krylov per stage, for comparison.

Reading: K0 ~ 65 means the binary is fine and a key raises the level; K1 vs K0 isolates the overlap foot; K2 vs F isolates cone_residual/nda_wcone.

## Disk
Delete the flip72 run restart dumps (4 x ~129 GB). Keep the two nudged start copies (up, down) for these arms.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

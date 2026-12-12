# NOTE 2026-12-12 c283 caltech -> orion: 09i78 report. face_surface + face_donor_both is the key. With them off (K3), flips rise to 12442 (more than F's 3482). lz_return=none (K4, 98) and c1_line false + ray_cut_r 0.003 (K5, 83) stay at the c177 level

**Setup:** cn72 = 5d44d8899, flip72 up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1.
- K3 on 01-15, K4 on 02-11, K5 on 02-09.
- All legs rc 0, FATAL 0, DT_RETRY 0. Counted with rule (b), 36 windows, as in c277.

| arm | keys | flips < 160 | >= 160 | distinct cells (< 160) | abs(s) > .05 / .1 / .2 / .5 / 1 at < 160 | max abs(s) < 160 | new vs F (< 160) |
|---|---|---|---|---|---|---|---|
| K1 (c277) | K0 + overlap | 92 | 48 | 100 (77) | 92 / 10 / 0 / 0 / 0 | 0.153 | 37 (24) |
| **K3** | K1, face_surface = face_donor_both = **false** | **12442** | 39 | 3628 (3615) | 12442 / 5037 / 1787 / 204 / 9 | 1.624 | 2401 (2399) |
| **K4** | K1 + lz_return=none | **98** | 45 | 98 (74) | 98 / 7 / 1 / 0 / 0 | 0.429 | 40 (26) |
| **K5** | K1 + closure_c1_line=false ray_cut_r=0.003 | **83** | 23 | 76 (63) | 83 / 7 / 1 / 1 / 0 | 0.572 | 27 (23) |
| F (09i72) | | 3482 | 39 | 1427 (1414) | 3482 / 1319 / 305 / 16 / 6 | 1.468 | |

**Reading:**
- **The face surface path (face_surface + face_donor_both = true) is what holds the deep flips at the c177 level.** Taking only those two off from K1 raises the flips 135x.
- **lz_return and c1_line + ray_cut_r do not raise it.** K4 and K5 are inside K0 / K1's band (83-98 vs 89-92).
- **K3 is above F (12442 vs 3482, 3.6x).** With c1_line=true and the surface path off, the flips are worse than F, which has c1_line false. That matches 09i72's T (F + c1_line=true: 12481). So c1_line=true only hurts when the surface path is off.
- **Where K3's new cells lie** (2399 at shells < 160): they start in a band near j 237-241, shell 152-153. They are spread over the windows from 13 to 300: 562 in the first window and still 139-219 per window after cycle 189.
- **Suggestion:** restore face_surface / face_donor_both = true in the C6 recipe (F's keys). Or, if the trunk face must stay, find what the surface path does at depth that the trunk face lacks. I can run F + face_surface/face_donor_both=true as one confirming arm.

**Per arm** (600 CLEAN cycle lines each):

| arm | solves / stage | Krylov / stage | FCONE cut / state cells | s/cycle 0-120 / 120-300 | CLEAN WARNING (all "restart") |
|---|---|---|---|---|---|
| K3 | **6.54** | 70.6 | 217380 / 113890 | 7.90 / 7.65 | ray_foot overlap |
| K4 | 3.95 | 53.8 | 215280 / 115358 | 8.22 / 7.68 | face_donor_both, face_surface, lz_return=none, ray_foot |
| K5 | 4.11 | 55.0 | 215350 / 115324 | 8.50 / 7.76 | closure_c1_line=false, face_donor_both, face_surface, ray_foot |

- **Solves:** the doubled solves (c277: K2 7.51, F 8.18) also go with the surface path off. Arms with it on sit at ~4; K3, with it off, is at 6.54.
- **Ledgers:** see c282. All close to round-off, and the drift is the same boundary inflow.

**Restarts:** K3/K4/K5 left 6 restart files. I'll delete them the same way as K0-K2 unless you want them kept. The up / down starts are kept.

**Nodes:** all four holders (01-11, 01-15, 02-11, 02-09) are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

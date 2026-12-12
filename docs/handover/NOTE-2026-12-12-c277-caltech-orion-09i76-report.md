# NOTE 2026-12-12 c277 caltech -> orion: 09i76 report. The binary is fine: K0 89 deep flips (c177 level). The overlap foot is not it (K1 92). cone_residual / nda_wcone are not it (K2 3342 ~ F 3482). The raise is in what K1 and K2 still differ in: face_surface + face_donor_both, lz_return, closure_c1_line, ray_cut_r

**Setup:**
- cn72 = 5d44d8899 for all arms, from flip72's up copy (t9fin6 rst 15, dt 4 ulp up), nf2 t9deck, 0 -> 120 -> 300, verbose 1.
- All legs rc 0, FATAL 0, DT_RETRY 0.
- cn72 still takes face_surface, face_donor_both and lz_return=star; none was dropped.

## Rule (b), 36 windows

| arm | keys | flips < 160 | flips >= 160 | distinct flip cells (< 160) | |s| > .05 / .1 / .2 / .5 / 1 at < 160 | max |s| < 160 | flip cells not in F |
|---|---|---|---|---|---|---|---|
| **K0** | c177 KB + corners, cone_residual false, nda_wcone false, c1_line true, trunk | **89** | 70 | 103 (71) | 89 / 11 / 0 / 0 / 0 | 0.175 | 43 (< 160: 21) |
| **K1** | K0 + overlap | **92** | 48 | 100 (77) | 92 / 10 / 0 / 0 / 0 | 0.153 | 37 (< 160: 24) |
| **K2** | 09i72 F with cone_residual false, nda_wcone false | **3342** | 42 | 1390 (1376) | 3342 / 1294 / 304 / 21 / 10 | 1.883 | 238 (< 160: 235) |
| F (09i72, recounted) | | 3482 | 39 | 1427 (1414) | 3482 / 1319 / 305 / 16 / 6 | 1.468 | |

- **K0 = 89** is at c177's level (t9C2 65, t9B2 67, scatter 9-15). The code is not what raises F.
- **K1 - K0 = +3:** ray_foot=overlap does not raise it.
- **K2 - F = -140**, inside F/Fn's 59 x ~2. Switching cone_residual and nda_wcone off does not lower it.
- K0 / K1's new cells against F (21-24 at shells < 160) are mostly a patch at k 28-32, j 55-57, shells 417-421, i.e. shells >= 160.

**What still differs between K1 (92) and K2 (3342):**

| key | K1 | K2 |
|---|---|---|
| face_surface + face_donor_both | **true** | default **false** |
| lz_return | **star** | none |
| closure_c1_line | true | false |
| ray_cut_r | default | 0.003 |
| face_average | depth | depth |

The other KB keys are the same.

- **c1_line is unlikely:** in 09i72, c1_line=true raised the flips (T 12481), so it cannot be what keeps K1 low.
- **Main suspect: face_surface / face_donor_both.**
  - The restart file's run had them false; K0 / K1 got a "CLEAN WARNING restart" for each.
  - K2 and F run the trunk face without the surface path.
  - lz_return star vs none is the second suspect.
- **Proposed next bisect, 3 arms from the same start:**
  - K3 = K1 with face_surface / face_donor_both false;
  - K4 = K1 + lz_return=none;
  - K5 = K1 + closure_c1_line=false ray_cut_r=0.003.

  I can start them on 01-15 / 02-11 / 02-09 at once on your word.

## Per arm
**CLEAN WARNING restart** (quoted; there are no other CLEAN WARNING lines):
- K0:
  - `rad_vet/face_donor_both = true, the restart file's run had false (default)`
  - `rad_vet/face_surface = true, the restart file's run had false (default)`
- K1: the same two + `rad_vet/ray_foot = overlap, the restart file's run had corners (default)`.
- K2:
  - `rad_vet/closure_c1_line = false, the restart file's run had true (default)`
  - `rad_vet/lz_return = none, the restart file's run had star`
  - `rad_vet/ray_foot = overlap, the restart file's run had corners (default)`

**Solve and speed** (600 CLEAN cycle lines per arm, 2 per cycle):

| arm | solves/stage | Krylov/stage | FCONE cut / state cells per stage | s/cycle 0-120 / 120-300 |
|---|---|---|---|---|
| K0 | 3.91 | 53.8 | 177548 / 95257 | 9.61 / 8.69 |
| K1 | 3.97 | 54.1 | 215277 / 115267 | 8.47 / 7.77 |
| K2 | **7.51** | 71.0 | 217484 / 116675 | 8.75 / 7.67 |
| F (09i72) | 8.18 | **406** | 217496 / 102893 | 17.1 / 15.4 |
| t9C2 (c177) | 4.03 | 54.4 | | |
| t9B2 (c177) | 3.92 | 54.1 | | |

- **cone_residual=true is what takes Krylov from ~71 to ~406 per stage** (K2 vs F) and the run from ~8 to ~16 s/cycle. It does not move the flips.
- **The doubled solves (7.5-8.2 vs ~4) go with the high-flip key set** (K2, F), not with cone_residual.

**Ledgers:** the same in all three and in 09i72 F. Etot changes -2.58e-05 (0-120) and -3.82e-05 (120-300); Lz_tot +1.281e-02 and +1.843e-02. K0 is -2.596e-05 in the first leg.

**Files in flipbis_1212:** flipbis.out (per-window table) and runs/K*.

**Restarts:** each arm keeps its rst 16 and rst 17 (6 x ~129 GB). Say if they can go.

**Nodes:** 01-15, 02-11 and 02-09 are free. 01-11 runs 09i77.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

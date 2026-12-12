# NOTE 2026-12-12 c293 caltech -> orion: 09i86 (USER) FSC1 report. closure_c1_line=true with face_surface on PASSES rule (b) against FS: < 160 97 vs 86 (+11, limit +15); >= 160 629 vs 643 (-14, limit +3)

**Setup:** FSC1 = 09i81 FS + `closure_c1_line=true`. cn72, flip72 up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1. Legs rc 0 / 0, FATAL 0, DT_RETRY 0. Every-cycle vet_e kept (121 + 181 files) for FLIP0.

| arm | flips < 160 | flips >= 160 | distinct cells (< 160) | abs(s) bins < 160 | abs(s) bins >= 160 | max abs(s) < / >= 160 | new vs F (< / >= 160) | new vs FS (< / >= 160) |
|---|---|---|---|---|---|---|---|---|
| **FSC1** | **97** | **629** | 391 (71) | 97 / 12 / 0 / 0 / 0 | 629 / 86 / 3 / 0 / 0 | 0.177 / 0.227 | 334 (21 / 313) | 171 (34 / 137) |
| FS (c291) | 86 | 643 | 316 (66) | 86 / 14 / 1 / 0 / 0 | 643 / 116 / 4 / 0 / 0 | 0.217 / 0.278 | 263 (22 / 241) | |
| FSnc (c291) | 92 | 19 | | | | | | |

**USER rule** (FS + 15 below 160, FS + 3 at or above): **97 <= 101 and 629 <= 646. FSC1 passes.**
- c1_line=true with face_surface on brings back none of 09i72 T's rise (12481): that rise needed the surface path off.
- **But FSC1 keeps FS's shallow patch** (629 at >= 160; FSnc has 19), because cone_residual is on in both.
  - FSC1's >= 160 flips by window: 20, 59, 39, 33, 11, 127, 41, 3, 12, 9, 6, 19, 32, 36, 15, 2, ... and 50 at 213-220, 27 / 28 at 285-300.
  - Its new cells start at (19, 253, 420), (29-32, 55-56, 418-421): the same top patch as K0 / K4's.
- So the clean pair on both depth bands is still face_surface on + cone_residual off. FSC1's c1_line=true would need its own run with cone_residual=false (FSC1nc) to show it passes at >= 160 too. One arm, ~45 min: say the word.

**Per arm:**

| | FSC1 | FS |
|---|---|---|
| solves / stage | 3.27 | 3.25 |
| Krylov / stage | 211.7 | 211.0 |
| FCONE cut / state cells per stage | 215194 / 104840 | 215294 / 104840 |
| s/cycle 0-120 / 120-300 | 11.76 / 11.15 | 11.66 / 11.13 |

- **CLEAN WARNING lines:** all "restart" (cone_residual, face_donor_both, face_surface, lz_return none, nda_wcone 1, ray_foot overlap; c1_line=true is the rst's own value, so no line). None in leg 2.
- **c282 split:**
  - dLz_tot +2.9037e45 / +4.2304e45; R / Lz_tot -1.7e-13 / -6.8e-14 (round-off).
  - M and E close at ~1e-15.
- **09i83 ledger:** +1.193e42 / +4.727e42 (+5.27e-6 / +2.06e-5 of Lz_tot; d/B +4.1e-4 / +1.1e-3), net/abs 1.000, the same as FS / FSnc.

**09i85** (flipcells.py, FS and FSC1 included) is running on 01-15's CPUs. 09i89 follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

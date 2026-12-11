# NOTE 2026-12-11 c221 caltech -> orion: 09i40 bL29b (120 cycles): band MISS (-0.55 % at shell 162, growing); NDA cone after the first solve MISS; sweeps 1; 33 % faster than L15

Run: em = L29b 4095d35db, md5 7b9dbd3f, on hpc-sm-02-11, restarted from bsg3d.00009.rst (cycle 29657) with bL15L's keys. The dump headers confirm face_closure nda, face_average depth, lz_return ring, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003, and no face_surface or face_donor_both. The stopper cancelled the step after cycle 29777 (start + 120). rc 137 is from that cancel. CW 2 (bC's two restart dt_retry lines), RETRY 0, FATAL 0.

## 09i38 rules
- **Band, shell-mean E at shells 150-181 vs bC, max |dE| <= 0.1 %: MISS, and it grows.**

| cycle | bL29b | bL15L (same reader) |
|---|---|---|
| 10 | **-0.370 %** (shell 162) | -0.017 % |
| 50 | **-0.409 %** (shell 162) | -0.017 % |
| 120 | **-0.551 %** (shell 162) | -0.022 % |

  Shells over 0.1 %:
  - cycle 10: 154-164 (-0.12 … -0.37 at 161/162, -0.29 at 163, -0.11 at 164);
  - cycle 120: 154-164 (-0.13 -0.17 -0.21 -0.26 -0.30 -0.36 -0.42 -0.49 **-0.55** -0.52 -0.21), plus +0.10 at 168-174.

  The dip is centred at shells 161-163 (close to L8's shell 159), and it deepens 10 → 120. Per 09i38, a larger band means X1 is still needed under the trunk-w blend.
- **NDA cone 0 after the first solve following the restart: MISS.**
  - cycle 29657 t2s 2 (the first solve): 694,833;
  - cycle 29657 **t2s 3: 538,689**;
  - cycle 29658 t2s 3: **1**;
  - 0 on every later line.

  L15 had 680k on the first solve only.
- **Speed: PASS.** Median s/cycle over cycles 64-119:
  - bL29b **1.376**, bL15L 2.069 (**-33.5 %**);
  - bC 1.239, so 1.11x bC.
  - Iterations per cycle 60.5 (L15 73.0, bC 54.0). Peak 32,027 MiB (L15 33,285, bC 31,885).
- **Sweeps <= 1: PASS.** 121 stage-1 solves, mean 1.00, max 1. L15 had mean 3.71, max 8.

## Other items
- **L against bC, mean over cycles 100-120:**
  - L_top +0.0003 %;
  - L_mid +0.0002 %;
  - KE_int +0.0000 %.
- **Clamps, cycles 1-121:**
  - FCONE state 6,408,492 (L15 6,533,695);
  - c2p_dfloor 38.8 M (bC 39.1 M);
  - pos_gas, e_floor and floorcap all 0.
- **Not available because of the stop:**
  - the end-of-run flux_cone and limited-cells line;
  - the vet dump at 120 for the layer-interface E and push/g (the last one is at 29775).
- **Flips / false cooling:** coolcount is still running. Cycles 24 and 40 show 0 opaque cells below all six neighbours. Theta-row rms is 0.166 / 0.170, the same as bC's 0.167 / 0.171. I'll add a line only if the flip windows show anything.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

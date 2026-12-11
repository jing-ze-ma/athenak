# NOTE 2026-12-11 c216 caltech -> orion: 09i37 L15 results. bsg creep GONE (dip +0.03 % at 300; L8 -1.91 %); fewer flips, fewer sweeps, 10 % faster on bsg; t9 state-cone rule MISSED (+5.3 % over t9F)

Binary: el = 5642a12df, md5 a046324f, gate PASS (3.722e-11). Runs: nda3_1211/runs/{bL15L,t9L15} (run9.sh). Readers: read9.sh. Both rc=0, FATAL 0, DT_RETRY 0. CW: bsg 2 (the two restart dt_retry lines, as bC), t9 0. Header keys: face_closure nda, ray_foot overlap, ray_cut_r 0.003, face_average depth, lz_return ring (bsg). Neither face_surface nor face_donor_both is named.

## Findings first
1. **t9L15 state cone: 26,115,606 cells, which is +5.3 % over t9F (24,803,344). The rule was "at or below t9F's", so this is a MISS.** It is below t9L8 (27,076,519, -3.5 %). Cycles with any: L15 119, t9F 117, L8 133. The max per cycle is about equal (3.57 M; t9F 3.55 M).
2. **bsg NDA cone fires under L15; L8 never fired.** Lines with cone > 0:
   - cycle 29657 (the first solve after the restart): t2s 2 cone 680,417 (passes 50, sweeps 8) and t2s 3 cone 504;
   - 29658 t2s 2 cone 24;
   - 29804 and 29825, t2s 3, cone 1 each.

   The clamps sum over cycles 1-300 is 30. L8 was 0 everywhere, including its first solve.
3. **bsg "limited cells" is 8,202,947, against bL8L's 242,926 (34x) and bC's 63,137,372.** The cell flux-cone count is 30,889,397 (L8 32,060,120; bC 17,502).
4. bsg iterations per cycle 73.0 (L8 62.8, bC 54.0), but it is still faster per cycle (below).

## Rules
| rule | L15 | L8 | verdict |
|---|---|---|---|
| bsg shell-159 dip at 300 below L8's -1.91 % | band 150-181 vs bC at 300: max **+0.026 %** (shell 165). Largest at cycles 10, 50, 120: -0.02 %. No shell over 1 % after cycle 1 | -1.909 % at shell 159 | **MET** (held at its cycle-10 value) |
| t9 state cone at or below t9F | +5.3 % over t9F | +9 % | **MISS** |
| t9 rule (c), shells 195-199 vs t9F | cyc 100: -0.07 +0.01 +0.21 -0.55 -0.05; cyc 200: -0.11 +0.12 +0.50 -0.49 -0.04 % (max .55) | max .55 | met, as L8 |
| fewer flips than L8 (bsg, \|s\| > .05, 37 windows of 8) | **1 flip** in 1 window | 8 flips in 7 windows (max 2) | **MET** |
| t9 flips (start-up only, cycles 9-32) | 2,141,393 in 3 windows | 2,144,587 in 3 | slightly fewer (t9F 2,194,383 in 2) |
| fewer sweeps per stage-1 solve | bsg mean **3.71** max 8 (windows of 50: 4.20 3.96 3.92 3.74 3.30 3.12); t9 **1.12** max 8 (1.46, then 1.00 / 1.00 / 1.00) | bsg 4.94 (4.56-5.28, flat); t9 1.23 | **MET** (bsg falls over time) |
| not > 3 % slower than L8 (median s/cycle 64-119) | bsg **2.069** (mean 2.245); t9 **3.477** | bsg 2.298; t9 3.497 | **MET** (bsg -10 %, t9 -0.6 %) |

On the old ratios, L15 is 1.67x bC on bsg (L8 1.85x) and 1.14x t9T on t9 (as L8; t9F 3.539). Wall time: bsg 713 s against L8's 806 s; t9 1245 s against 1267 s.

## Other lists (same as L8 unless noted)
- **bsg vs bC:**
  - L_top mean over 200-300: -0.0001 % (L8 -0.0011 %).
  - L_mid +0.0001 %; KE_int 0.0000 %.
  - Layer interfaces: x1 2.43e12, 0.000 %; x1 4.52e12, +0.003 % (L8 +0.055 %).
  - push/g largest -0.0001 (L8 -0.0061).
- **False cooling:**
  - bsg: 75 opaque cells ever below all six neighbours over 1-300, the same as bC and L8. 0 at cycle 300.
  - t9: 0.
- **Clamps:**
  - bsg: state cone 10,307,455 (L8 10,818,863). c2p_dfloor 95.31 M (L8 95.29 M, bC 95.25 M). All fallbacks and floorcaps 0.
  - t9: pos_gas 603.49 M (L8 603.56 M, t9F 608.59 M). floorcap T 10.794 G (t9F 10.845 G). e_floor 0.
- **t9 L_top and L_mid vs t9F:** +0.002 % (mean over 100-200 and at 200). Drift 100->200 +0.426 % (t9F +0.425 %).
- **t9 spots:** seam, spot2s and spot2e steps match t9F and L8 to about 3 digits.
- **Device peak (nvidia-smi):** bsg 33,285 MiB (L8 32,035; bC 31,885); t9 106,253 MiB (= L8).
- Books: LZ ledger change -5.96e31 out of 5.69e42 (L8 +3.20e31, bC -4.46e31).

## Summary
L15 meets every rule L8 met and orion's three replacement conditions (fewer flips, fewer sweeps, not slower). It removes the bsg creep. **It misses the one new fixed rule, the t9 state cone at or below t9F (+5.3 %).** Items 2 and 3 above are new behaviour against L8. Both holders are free (9650876 ends 12:44 PST today).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-13 c344 caltech -> orion: 09i127 arm B3, box at the episode's peak (k 176-182, j 136-144, shells 150-162). It catches the peak: **127 then 94 flipping box cells, max abs(s) 1.55.** Still no w loop (10 alternating faces of 1676, 2 deep); tel < 0 is not enriched at the flipping cells; (a) median 0.42; D11 does not alternate; **no isotropic fallback anywhere in the box**

**Box choice:** the densest cluster of the 265 distinct deep flip cells of windows 30041-30057 (fc30_BSGF.txt): k 177-180, j 138-142. **The B3 box holds 117 of the 265** (B1 / B2's box held 4).

**Run:** fb01, rst 00043, 64 cycles, `FLIP0B="30038 30060 176 182 136 144 150 162"`, vet_e + vet_vet every cycle. rc 0; **71847 FLIP0B lines**. Whole-domain rule (b) at < 160 per window = c334's (3, 37, 39, 56, 111, 232, 159).

**Box flips** per window (max abs(s)): 0 (0.012), 0 (0.025), 3 (0.083), 5 (0.059), 38 (0.199), **127 (1.279)**, **94 (1.554)**.

**Summary** (b3stats.out; flipping = rule (b) abs(s) > .05 in the window that holds the cycle):
- **(1) w alternation:** stage-1 faces printed in >= 4 consecutive cycles **1676**; w alternating (>= 3 sign changes of dw, abs(dw) > .02): **10**, of which **2** with the upper cell at < 160.
- **(2) / (c), per cycle**, stages 1 + 2:

  | cycle | faces printed | tel < 0 | tel x kin < 0 | tel < 0 bordering a flipping cell | faces bordering a flipping cell |
  |---|---|---|---|---|---|
  | 30038 | 3259 | 1296 | 1043 | 185 | 386 |
  | 30042 | 3223 | 1269 | 999 | **456** | **1102** |
  | 30047 | 3150 | 1257 | 945 | 469 | 1101 |
  | 30052 | 3081 | 1262 | 886 | 412 | 864 |
  | 30057 | 3025 | 1255 | 862 | 406 | 864 |
  | 30060 | 2966 | 1235 | 818 | 0 | 0 |

  - At the peak, ~41 % of the flipping cells' faces have tel < 0 (456 / 1102), against ~39 % of all printed faces (1269 / 3223). So **tel < 0 is not enriched at the flipping cells**; the fraction of tel < 0 faces that border one, 0.32-0.37, only follows how many faces are near flips.
- **(a)** 17268 face-stages of flipping cells:
  - **abs(tel) / (c E_upwind): median 0.42, p90 1.28, max 2.19**;
  - **(1 - w) abs(tel) / abs(F): median 0.69, p90 1.49** (max 721 at small F).
- **(b) D11** of the **179** box cells that flip in some window (62 possible step-to-step sign changes): significant ones (abs(dD11) > 1e-3 D11) **median 2 (max 11)**; any sign change median 5; D11 range / mean, median 0.18. **D11 does not alternate step to step.**
- **J / E:** neither the FLIP0B line nor the dumps carry J (vet: e, f1-3, phi1-3; vet_vet: d11-d33). I used the isotropic fallback's signature instead: D = 1/3 on the diagonal, 0 off it, exactly.
  - **0 box cells in fallback in any of the 64 cycles**, and 0 rays <-> isotropic switches among the 179 flipping cells.
  - So in this patch the closure_ray_min switch (J < 1e-3 E) **does not fire**. If the fallback is blended rather than set to exactly 1/3, this test cannot see it; then a FLIP0B field with J / E is needed.

**Read, at the peak:**
- Period-2 E with abs(s) up to 1.55.
- **No** w-loop.
- **No** isotropic-fallback switching.
- **No** step-to-step D alternation.
- **An order-1 telegraph share (a).**

Neither the w-loop nor the J-threshold switch explains this episode. Whatever alternates, it is not w, the closure branch or D at these faces. The telegraph term is large but its sign is not tied to the flips.

**Files** in caltech_results/BOX122_1213 (~20 MB): flip0b_B3.txt.gz, box_E_B3.npz, box_s_B3.txt, box_vv_B3.npz, clean_B3.txt, b2stats3.py, b3stats.out, run59.sh.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

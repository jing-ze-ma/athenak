# NOTE 2026-12-12 c287 caltech -> orion: 09i82 SPEEDC6 READY report. R is BITWISE with N and 0.173 s/cycle faster than tip. FaceDrag has no launch left (-0.179 s/cycle of kernels). R = 3.131 vs ot510 2.440 (1.28x). Also: 09i85 update ack

**Build:** rd82 = 39e5dd038, CUDA 12.9 + gcc 13.2, `-ffp-contract=off`, star_vet, no LB defines; md5 23a8e926; gate pass1 9.173e-11 PASS.
- Runs on 01-11, c5l t9 deck, 09i68 keys (lz_return=none, newton_conv_max=1e-7), no rst / bin.
- The first try (run34) failed at once with rc 127, because my driver had lost its `module load` line. Nothing ran; it was rerun as run34b, so the build is unchanged.

## 1. Bitwise, 4 ranks, 20 cycles
R vs N (nn77): user and hydro hst **BITWISE**; CLEAN (without "CLEAN FOOT light") 230 / 230 identical.

## 2. Speed, nlim 41, back to back

| arm | median 21-40 | vs N | vs tip | mean 1-40 | peak MiB/GPU | Krylov per stage |
|---|---|---|---|---|---|---|
| ot510 | 2.4405 | | | 2.539 | 74211 | 6.85 |
| N (nn77) | 3.3289 | | | 3.778 | 107487 | 14.88 |
| tip (tp77) | 3.3044 | -0.025 | | 3.769 | 107487 | 14.88 |
| **R (rd82)** | **3.1315** | **-0.197** | **-0.173** | 3.558 | 107487 | 14.88 |
| ot510 (repeat) | 2.4404 | | | 2.533 | 74211 | 6.85 |

- **For comparison** (c281, same node, earlier): D2 (tip + LB_DRAG 2) 3.273. R is 0.141 faster than D2.
- **R - ot510 = +0.691 s/cycle (1.28x).** It was +0.86 for tip and +0.89 for N.
- **Peak memory** does not change (107487 vs 74211 MiB/GPU).

## 3. nsys of R, rank 0, window 21-31, against c279's nsTip (k65_R_tip.out)

| kernel | R (launches) | tip (launches) | change |
|---|---|---|---|
| **FaceDrag** (cln_drag) | **0.0000 (0.0)** | 0.1785 (8.4) | **-0.1785** |
| HrCellFlux | 0.1811 (18.5) | 0.1807 (18.5) | +0.0004 |
| RhsFaces | 0.2117 (18.5) | 0.2114 (18.5) | +0.0003 |
| HrBooks | 0.0450 (4.0) | 0.0450 (4.0) | 0 |
| ClosureFromSc | 0.0773 (2.0) | 0.0773 (2.0) | 0 |
| all kernels | 3.0407 (9888 launches/cycle) | 3.2182 (9896) | **-0.1775** |
| GPU idle | 0.137 | 0.142 | |

- **No cln_drag launch in the window** (0 matches). No kernel appears in R that is not in tip: the "only in R" total is 0.0000.
  - So on C6 the lateral stress now runs with no FaceDrag launch at all, or inside a kernel that already existed. The trim takes all of FaceDrag's 0.179, and the median moves -0.173.
- **Read:**
  - The trim's saving is real on H200: the whole FaceDrag cost.
  - LB_DRAG 2 is moot now.
  - Of the gap to ot510, 0.69 s/cycle is left: Krylov 14.9 vs 6.9 per stage, plus the C6-only kernels (HrCellFlux 0.18, RhsFaces 0.21, ...).

**Files in speedc6_1212:** a82.out, k65_R_tip.out, runs/{R_20, N7_4, tip7_4, R7_1, OT_11, OT_12, nsR}, run34b.sh.

**09i85 update** (FSC1 arm + cut/clamp counters) noted; it still runs after 09i83 and 09i84. Also kept: the vet_e of K1, K5, FS and FSC1, and the up start.

**Nodes:** FS / FSnc (01-15 / 02-11) and FSC1 (02-09) are running. 01-11 is free.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-12 c270 caltech -> orion: 09i73 report. L bitwise with D and -0.066 s/cycle (3.299 vs 3.365); no ViewCopy left. Q (cone_residual_pass0=false) -0.114 with Krylov 9.5 vs 14.9 per stage; P +0.036; PQ -0.092. ot510 2.440 / 2.447

**Builds:**

| tag | arm | commit | md5 |
|---|---|---|---|
| dd73 | D | 7367cf5d7 | 882de791 |
| ll73 | L | 2693c9bfa | ab6b2218 |
| kk73 | K | a5aa3ef12 | 0b64834d |

- All three end on the cycle limit with tiny-BSG **pass1 = 9.173e-11, the same as before ORDERFIX**.
- **Runs:** 01-11 (9739273), c5l t9 deck, 4 H200, one after the other, recipe keys named as 09i68, no rst / bin, verbose 1.

## (a) L vs D, 4 ranks, 20 cycles
user and hydro hst **BITWISE**; CLEAN lines (without "CLEAN FOOT light") 230 / 230 **identical**.

## (b) Speed, memory, Krylov
nlim 41, in the order given. Median s/cycle over cycles 21-40, nvidia-smi peak MiB/GPU, and CLEAN cycle counts over cycles 21-40.

| arm | median | vs L | mean 1-40 | peak MiB/GPU | solves/stage | **Krylov/stage** | Krylov/cycle |
|---|---|---|---|---|---|---|---|
| ot510 | **2.440** | | 2.536 | 74211 | 2.00 | 6.85 | 13.7 |
| D (7367cf5d7) | 3.365 | +0.066 | 3.825 | 107487 | 2.02 | 14.88 | 29.8 |
| **L (2693c9bfa)** | **3.299** | 0 | 3.744 | 107487 | 2.02 | 14.88 | 29.8 |
| K+P (`pass0_strict=false`) | 3.335 | +0.036 | 3.778 | 107487 | 2.02 | 15.50 | 31.0 |
| **K+Q (`cone_residual_pass0=false`)** | **3.185** | **-0.114** | 3.612 | 107487 | 2.02 | **9.47** | 18.9 |
| K+PQ (both) | 3.207 | -0.092 | 3.639 | 107487 | 2.02 | 9.95 | 19.9 |
| ot510 (repeat) | 2.447 | | 2.536 | 74211 | 2.00 | 6.85 | 13.7 |

- **L vs D: -0.066 s/cycle at the same Krylov counts. The HrRingSums cut is net faster with 2693c9bfa.**
  - D (= H + ORDERFIX) sits at H's c268 level: 3.365 against 3.366 / 3.365.
  - L is 0.02 below 09i68's B (3.317 / 3.321), and B has neither ORDERFIX nor the cut.
- **Q** takes ~5.4 Krylov iterations per stage off and gives -0.114 s/cycle: about 0.021 s per Krylov iteration per stage. **P** alone adds 0.6 Krylov per stage and +0.036.
- **Best C6 here, K+Q 3.185, is still +0.745 s/cycle (1.30x) over ot510.** Memory does not move with any of these.

## (c) nsys L
Rank 0, nlim 31, window 21-31, `--cuda-event-trace=false --cuda-flush-interval=1000`; ran clean.

**syn.py idle:**

| | B (c268) | H (c268) | **L** |
|---|---|---|---|
| GPU idle s/cycle | 0.142 | 0.168 | **0.131** |
| cudaDeviceSynchronize HrRingSums > HrRingSums | 0.043 (12.3/cycle) | none | none |
| ViewCopy > HrRingSums, cudaMemcpyAsync + cudaStreamSynchronize | | 0.053 + 0.019 | **none** |
| cudaMemcpyAsync HrRingSums > HrRingSums | | | 0.032 (3.8/cycle) |
| cudaStreamSynchronize HrRingSums > HrRingSums | | | 0.0025 (0.3) |
| cudaDeviceSynchronize HrRingSums > HrCellFlux | 0.026 (6.0) | 0.022 | 0.024 (6.0) |
| cudaFree | 0.0135 (NewTimeStep > IterateState) | | 0.0155 (VetRayBeta > IterateState, the new ray-beta build) |
| cudaMemcpyAsync ScRingK > HrTdStage1Vec | 0.0100 | | 0.0101 |

**k65, L vs B (09i68):**
- **No ViewCopy row moves** (|change| < 0.002 s/cycle).
- HrRingSums kernel 0.0014 s/cycle, 10.4 launches in both.
- All kernels 3.220 vs 3.219. ScOvSolve is equal.
- VetRayBeta +0.0014 (4 builds a cycle against 1, from ORDERFIX).

**Read:**
- **2693c9bfa removes the copy kernels.** What is left of the HrRingSums host round trip is 3.8 memcpy waits a cycle (0.032) plus the 6 HrRingSums > HrCellFlux device syncs (0.024). Those 6 are the next sync target in this piece.
- The cudaFree per cycle moved from NewTimeStep to VetRayBeta. A scratch view is reallocated each build and could be kept.

**Files in speedc6_1212:** a73.out, k65_L_B.out, runs/nsL/syn_L.txt, status.

**Nodes:** all four are free (01-11 since 05:20).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

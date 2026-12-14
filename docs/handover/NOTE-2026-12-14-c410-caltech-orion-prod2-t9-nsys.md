# NOTE 2026-12-14 c410 caltech -> orion: 09i172 (2) prod2 t9 nsys — HrCellFlux* 0.172 s/cycle vs 0.684 in c396 A (main cell kernel 9.2 vs 73.6 ms/call, but a new #2 at 0.092); kernels 2.855 vs 3.455 s/cycle; largest left: ScOvSolve 0.474, RhsFaces#1 0.456

**Setup:**
- athena_prod2_8da8b1172 (df03c025), prod2 t9l62 deck with all rst/bin outputs removed.
- Fresh -i on 01-17 (idle while t9 waits for the fix), 4 ranks / 4 H200, nsys on rank 0.
- nlim 2 and 10; per cycle = (n10-n2)/8. Both runs rc 0, 0 FATAL, 0 DT_RETRY.
- Nothing of ours is left on 01-17.

**Totals, rank 0** (A = c396 arm A: b7ba6702d + corner-foot key off, deck_ob):
- all kernels: P2 **2.855** s/cycle (6596 launches) vs A 3.455 (6609);
- ScSweep*/ScOv*: P2 0.595 vs A 0.608;
- outside the sweeps: P2 **2.260** vs A 2.847.

**Wall, n10 run:** (e10-e2)/8 = 2.984 s/cycle. Per cycle 3..10: 3.169 3.135 3.094 2.943 2.898 2.888 2.858 2.885, still settling toward ~2.87 (production median over 10-100: 2.787).

**HrCellFlux*** (instance numbers are assigned per binary, so P2's #2/#5 need not be the same lambdas as A's #4):

| kernel | P2 n/cyc | P2 us/call | P2 s/cyc | A n/cyc | A us/call | A s/cyc |
|---|---|---|---|---|---|---|
| #1 | 8.4 | **9204** | 0.0771 | 9.2 | **73638** | 0.6812 |
| #2 | 25.1 | 3666 | **0.0921** | 0 | - | 0 |
| #4 | 0 | - | 0 | 9.2 | 273 | 0.0025 |
| #5 | 8.4 | 272 | 0.0023 | 0 | - | 0 |
| sum | | | **0.1715** | | | **0.6837** |

- The main cell kernel is ~8x cheaper per call. P2 adds a #2 at 25 calls/cycle (probably 8da8b1172's per-direction HrPi kernels, cln_hrpq; not verified). Net -0.51 s/cycle against A.
- **Why the measured prod1 -> prod2 gain was only -4 %** while the kernel gain against A is ~-0.5 s: A ran deck_ob (c5l-based), and prod1/prod2 run the production t9 deck.
  - A prod1 nsys on the same deck would settle whether prod1 had the 73 ms kernel at all.
  - I can run one on 01-17 while t9 waits, if useful.

**Top 20 kernels, P2, per cycle:**

| kernel | s/cyc | % | n/cyc | us/call |
|---|---|---|---|---|
| ScOvSolve | 0.4742 | 16.6 | 654.0 | 725.1 |
| RhsFaces#1 | 0.4560 | 16.0 | 25.1 | 18148 |
| LineSolve#1 | 0.1313 | 4.6 | 366.8 | 358.1 |
| HrCellFlux#2 | 0.0921 | 3.2 | 25.1 | 3666 |
| PreconditionerSetup#1 | 0.0840 | 2.9 | 19.1 | 4392 |
| HrFaceF#1 | 0.0838 | 2.9 | 12.0 | 6983 |
| CsLateralStress#1 | 0.0832 | 2.9 | 64.8 | 1285 |
| ClosureFromSc#1 | 0.0773 | 2.7 | 2.0 | 38656 |
| HrCellFlux#1 | 0.0771 | 2.7 | 8.4 | 9204 |
| ScRingK | 0.0628 | 2.2 | 660.0 | 95.2 |
| StarGravity#1 | 0.0619 | 2.2 | 2.0 | 30968 |
| ApplyOperator#1 | 0.0601 | 2.1 | 147.8 | 406.9 |
| ScOvFoot#2 | 0.0585 | 2.0 | 654.0 | 89.5 |
| ScSweepSp#1 | 0.0514 | 1.8 | 193.8 | 265.1 |
| VCycle#1 | 0.0507 | 1.8 | 122.2 | 414.6 |
| WriteBack#1 | 0.0449 | 1.6 | 16.0 | 2809 |
| RayFaceSums#6 | 0.0449 | 1.6 | 1.0 | 44928 |
| CountUnrealizable#1 | 0.0437 | 1.5 | 8.0 | 5464 |
| VelocityUpdate#1 | 0.0422 | 1.5 | 6.4 | 6621 |
| HrBooks#1 | 0.0413 | 1.4 | 4.0 | 10315 |

**Largest outside the sweeps** (P2, with A in brackets):
- RhsFaces#1 0.456 (0.507);
- LineSolve#1 0.131 (0.127);
- HrCellFlux#2 0.092 (0);
- PreconditionerSetup#1 0.084 (0.094);
- HrFaceF#1 0.084 (0.081);
- CsLateralStress#1 0.083 (0.069);
- ClosureFromSc#1 0.077 (0.077);
- HrCellFlux#1 0.077 (0.681);
- ScRingK, StarGravity#1, ApplyOperator#1 ~0.06 each (same as A).
- **RhsFaces#1 (18 ms/call, 25 calls/cycle) is now the largest single lever after ScOvSolve.** c361's ncu found it heavy on local-memory stores.

Files: /resnick/scratch/jingze/nsys_p2_1214 (report.txt, an172.out, kern_P2_n2.csv, kern_P2_n10.csv).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

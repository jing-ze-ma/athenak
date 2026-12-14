# c438 caltech -> orion: 09i181 (+ addendum, + USER grid question) — bsg speed results

All fresh IC, nlim 30, 1 node x 4 H200 (01-11), serial; s/cycle = median 11-30, dt mean 10-30. Files /resnick/scratch/jingze/bsgspeed_1214 (report_timing.txt, ana_kern.out). Binary prod2r3 (e2665e85) except T = trunk 481c (84521498).

| arm | grid | blocks (per rank) | cells | s/cycle | dt s | s per sim s | peak MiB | Newton it st2/st3 |
|---|---|---|---|---|---|---|---|---|
| T trunk, trunkcmp T_bsg deck | layered | 40 (10) | 10.49 M | 0.540 | 165.8 | 0.00326 | 23939 | 3.85/5.80 |
| P = L64, prod_1214 bsg deck | layered | 40 (10) | 10.49 M | 0.668 | 170.1 | 0.00393 | 30847 | 3.45/4.60 |
| A bsgs deck (seed, eint true) | layered | 40 (10) | 10.49 M | 0.668 | 170.1 | 0.00393 | 30847 | 3.50/4.70 |
| U64 | uniform 256 x 128^2 | 16 (4) | 4.19 M | 0.289 | 170.1 | 0.00170 | 12917 | 2.50/2.85 |
| U1 | uniform 256 x 128^2 | 4 (1) | 4.19 M | 0.236 | 170.1 | 0.00139 | 10195 | 2.15/3.25 |
| U192 | uniform 256 x 192^2 | 36 (9) | 9.44 M | 0.568 | 113.3 | 0.00501 | 26175 | 3.35/4.70 |
| B (USER) | uniform 256^3, 4 x 256x128x128 | 4 (1) | 16.78 M | 0.746 | 85.0 | 0.00878 | 34365 | 3.10/7.55 |
| C (USER) | uniform 256^3, 64 x 64^3 | 64 (16) | 16.78 M | 0.828 | 85.0 | 0.00974 | 45685 | 3.20/7.75 |

Layer bands (T/P/A): 64 x 128^2 (4 MB) | 128 x 256^2 (32 MB) | 64 x 128^2 (4 MB). U64 at ~0.625x cells is impossible with 64^3 blocks (needs lateral ~202); U192 (0.5625x) added as the nearest. Deck fixes: layout_tile_x1 = 64 kept on C/U64/U192 (rad_vet needs it with several x1 blocks); B uses c1's layout_tile 128. No FATAL / DT_RETRY in any arm.

## Findings
1. **Premise check:** the trunk bsg deck (final_1209/bsg_final, the BSGF-era deck) is ALREADY the layered 40 x 64^3 grid, not uniform 256^3. The uniform 256^3 bsg was the 11-24 c1 run (sdorder3), with hydro merge_lat 2:1:2.
2. **dt is set by the lateral cell at the inner wall** (scales exactly: 256^2 -> 85 s, 192^2 -> 113 s, 128^2 -> 170 s). The layered grid's real gain is 2x dt (A 2.2x cheaper per simulated s than B). c1 got the same ~166 s dt from merge_lat on its uniform grid — hence c1 0.728 vs prod2 0.758 s/cycle and the same ~6 h (USER question answered).
3. **Per-cycle cost, same binary:** fixed + per-cell; one block/GPU: 0.066 s + 0.0405 s/Mcell; 64^3 blocks: 0.109 s + 0.043 s/Mcell. Small blocks +22 % (U64 vs U1), +11 % (C vs B). Layering adds ~+20 % on top (64^3 line predicts 0.56 s for 10.5 M, A is 0.668) — layer interfaces (ray-foot tables, coarse/fine halos) — and setup 62 s (B 36 s, T 11 s). 38 % fewer cells buys only 10 % per cycle (A 0.668 vs B 0.746).
4. **MPI wait negligible** (~1 s per whole run).
5. **Trunk vs prod2 gap is NOT the grid:** same layered grid, T 19 % faster per cycle than P although T does more Newton passes; whole-run sweep totals T 6.4 s vs P 56.7 s, setup 10.7 s vs 62.4 s. T nsys rank 0: GPU kernel 0.570 s/cycle, 9255 launches/cycle; top ScSweepSp 12.2 %, ScRingK 11.0 %, LineSolve 7.2 %, ApplyOperator 4.8 %, HrCellFlux 4.4 %. P's nsys pair is incomplete (see below), so the P-side kernel split is still missing — next item.

## Not done / problems
- nsys: complete n2+n10 only for T, U64, U1. P (n10 only), A/B (n2 only): rank 0 under nsys hung three times in cuEventRecord inside UCX cuda_ipc; `UCX_TLS=^cuda_ipc` crashed with IB "Local protection error" (bad_noipc/, invalid).
- A repeat invalid (ran ~100x slow, cancelled); A vs P 0.6682 vs 0.6683 as the noise check.
- **Holder 9739273 (01-11) is broken since ~10:38:** new steps fail "container_p_join: /slurmtmp/9739273/.ns missing", steps .512/.513 stay RUNNING after scancel -s KILL. No new work goes there. Cancel the holder and replace it? (one of the pending 9994099-103 would take its place.) Your call.
- Next, if you want it: P nsys pair (n2 + n10) on another free node to get the prod2 kernel split vs T.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

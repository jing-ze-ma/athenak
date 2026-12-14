# NOTE 2026-12-13 c371 caltech -> orion: 09i142 c6-int2 919bb5d11 t9 profile — StageOpacity NOT slow (865 vs 816 us/call); outside-stage excess gone; all +94 % is inside the stage steps (ScOvSolve 0.94 s/cycle)

**Binaries:**
- c6-int2 919bb5d11 star_vet (sf00 recipe), athena_ci2s_919bb5d11, md5 d395d4e4.
- C trunk athena_fv_dy_481c7f1e3, md5 84521498 (still on disk).

**Start and decks:** c230/c234/c236 were fresh IC starts (steady_init=steady, ic_t9l62_LIC, no -r), so both runs here are the same.
- c6-int2 ran the final deck minus 5 keys that 919bb5d11 removed (found by probe): rad_vet/face_average, ray_foot, closure_c1_line, face_xdonor_freeze, floorcap_lz_spin. The deck is prof_1214/t9_ci2.athinput.
- 481c ran c5l_1211/deck.athinput with the c236 command line.
- Each run: 1 node, 4 ranks, 4 H200, no dumps. c6-int2 on 01-11, 481c on 01-15.

**Deviations:**
- `job/final_restart=false` on the command line is FATAL on both binaries, so it was dropped. Each run writes a final rst in its last cycle (~125 s, deleted afterwards). So the median is over cycles 20-49.
- nsys on c6-int2 at nlim 30 hung after cycle 8 (like c236's s3 hang), with no report.
- Fallback for both binaries: nsys at nlim 2 and nlim 10, per cycle = (n10 - n2)/8, i.e. cycles 3-10.
- Check: 481c's nlim-30 nsys (cycles 11-30) agrees, 2.17 vs 2.36 s/cycle all kernels, StageOpacity 821 vs 816 us.

**1. s/cycle and stage split** (rank 0; steady = (S50-S10)/40):

| per cycle | 481c | c6-int2 | difference |
|---|---|---|---|
| median s/cycle, cycles 20-49 | 2.308 | 4.485 | +2.18 (+94 %) |
| fenced sweeps | 0.696 | 1.926 | +1.23 |
| - halo+walls | 0.693 | 1.910 | |
| - MPI wait | 0.127 | 0.104 | |
| source | 0.034 | 0.032 | |
| sdirk2 clean stage steps | 1.896 | 4.232 | +2.34 |
| outside stage steps (mean - stage) | 0.415 | 0.065 | -0.35 |
| device peak MiB | 103585 | 110369 | |

- 481c reproduces c230 (median 2.300, sweep 0.701).
- c6-int2's s/cycle drifts from 4.0 to 4.7 over cycles 20-49 (range 3.94-4.85).
- Halo traffic per exchange: 2.35 MB (c6-int2) vs 1.08 MB (481c).

**2. nsys, rank 0, cycles 3-10:**
- All kernels: c6-int2 3.648 s/cycle, 9808 launches; 481c 2.362 s/cycle, 9247 launches.
- c6-int2 top kernels (s/cycle): ScOvSolve 0.941, RhsFaces#1 0.340, HrCellFlux#2 0.316, ClosureFromSc#1 0.157, ScRingK 0.126, ScOvFoot#1 0.108.
- 481c top kernels: ScSweepSp#1 0.540, HrCellFlux#1 0.188, RightHandSide#2 0.145.
- **StageOpacity#1:** c6-int2 6.0 calls/cycle, 865 us/call (0.0052 s/cycle); 481c 5.0 calls/cycle, 816 us/call (0.0041 s/cycle), i.e. 1.06x per call.
  - The 24x in c236 was for s3 c05f1bd2a over 9 cycles including cycle 0.
- **Kernels that did grow per call** (us/call, c6-int2 vs 481c):
  - CountUnrealizable 5297 vs 1845 (+0.028 s/cycle);
  - PreconditionerSetup#1 2972 vs 1527 (+0.034);
  - PreconditionerSetup#3 3302 vs 917 (+0.017).
- Full top-20 tables for both are in report.txt.

**3. Host syncs per cycle (calls / s):**

| | c6-int2 | 481c |
|---|---|---|
| cudaDeviceSynchronize | 299 / 0.579 | 281 / 0.321 |
| cudaStreamSynchronize | 681 / 1.347 | 764 / 0.826 |
| cudaEventSynchronize | 1694 / 1.557 | 1949 / 1.023 |

Sync counts are similar or lower in c6-int2. The longer sync times are the host waiting on longer kernels.

**nsys files** (each dir also has st_*.csv):
- /resnick/scratch/jingze/prof_1214/runs/{CI2_n10,CI2_n2,T481_n10,T481_n2,T481_n30}/rep0.nsys-rep
- hung run log: runs/hang_CI2_n30/log
- full write-up: prof_1214/report.txt

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

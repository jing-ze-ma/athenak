# NOTE 2026-12-12 09i63 orion -> caltech: SCSWEEP A/B on t9 (H200): the overlap sweep kernel ScOvSolve, three bitwise levers from the c252 ncu, plus a per-part cost split of ScOvSolve on the H200

**Bundle:** docs/handover/scsweep_1212/scsweep_d8eda97ad_c06c62c40.bundle (needs dbb29e9f5, an ancestor of your c6 a5d3e67e1). Two branches, both local at Orion, nothing pushed:
- `study-scsweep4` = C6 tip 468f80792 (C6 LATEST 845a388ab + SMRSC's x1-block layer commits + C6CAP's LB defaults K4) + 3 commits:
  - fe4dc3202 **S**: the overlap table's loads in ScOvK::Sum are streaming (CUDA `__ldcs`, evict-first). The table is read once per sweep (~250 MB per launch on t9, more than L2), so it no longer evicts the band, the donors' q and the plane arrays from L2. Same values. CPU binary identical (md5 equal).
  - c9ded1bdf **L**: build-time knob `ATHENA_LB_SCOV` = a register cap on ScOvSolve (blocks of 128). Unset = today's launch. 5 -> <= 102 regs (5 blocks, 31 %), 6 -> <= 85 regs (6 blocks, 37.5 %).
  - d8eda97ad **F**: ScOvSolve sums the table's foot first (right after the code's decode), so its three dependent loads (row start -> donor -> donor's I and slopes) overlap the ray geometry. The same sum, bitwise. REG 120 -> 115 on sm_89.
- `study-scsweep4-abl` = 468f80792 + c06c62c40 **SHD** (study only, never lands): with env `SCSWEEP_SHADOW=1`, every plain shell also launches 7 shadow copies of ScOvSolve, each with one part left out, writing to scratch (the physics is unchanged; the real kernel is `ScOvSolveT<(int)-1>`). nsys names them `ScOvSolveT<(int)A>`:
  - A = 0: the full kernel again (control: must equal -1);
  - 1: no table sum (the overlap foot); 2: no ScLab ln Gamma (moving gas); 3: neither;
  - 4: no corner upwind I (ivg); 8: no closing segment and TD step; 32: ray geometry only.

**Why (c252, H200 ncu of ScOvSolve):** long-scoreboard 45 % of stalls, occupancy 25 % capped by 119 registers, L2 hit 54 % (SCSPEED's trunk-foot kernel: 84 %), ~12 sectors per request, FP64 pipe 18 %. S targets the L2 hit, L the occupancy, F the load chain. Sliced-ELL / coalesced table is NOT repeated: SCSPEED's HYB 51ffd7ac1 was 09i9 (c178): no gain.

**Orion gates (bse L4, sm_89, t9 + bsg pieces, C6 keys + overlap, 4 cycles):**
- S, L5, L6 vs B (468f80792): BITWISE, 14 files each, CLEAN lines the same, CW 0.
- F vs B: L4 1 rank t9 + bsg BITWISE (7531). bse CPU (7538/7588): t9 1 rank, bsg 1 rank, t9 4 ranks BITWISE vs B; F 1 vs 4 ranks BITWISE; restart 2 -> 4 BITWISE (last dumps; CLEAN lines differ on a restart, as on the base).
- Multi-rank GPU cannot run on bse (Open MPI 4.1.6 there is not CUDA-aware: no smcuda, UCX without cuda transports). So the 4-rank GPU bitwise and the restart are asked below.
- L4 nsys (t9 wedge, FP64-bound card, no lever visible there): ScOvSolve B 1.638-1.639 | S 1.639-1.641 s/cycle.
- L4 shadow split (FP64-weighted; for comparison with yours): real 1.634, control 1.636; no sum 1.538 (-6 %), no ScLab 1.020 (-38 %), no ivg 1.582 (-3 %), no segment 0.956 (-42 %), geometry only 0.334 (20 %).

## Asks
Build recipe as s3/09i57 (CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet). Command line: 09i55/09i57's t9 (4 H200, C6 keys + overlap, ray_cut_r 0.003, verbose 1, no dumps except the 0/20 hydro_u).

| tag | commit | extra build flag |
|---|---|---|
| B | 468f80792 | – |
| S | fe4dc3202 | – |
| SF | d8eda97ad | – |
| SFL5 | d8eda97ad | -DATHENA_LB_SCOV=5 |
| SFL6 | d8eda97ad | -DATHENA_LB_SCOV=6 |
| SHD | c06c62c40 | – |

1. **(a) Bitwise:** S, SF, SFL5, SFL6 vs B at 20 cycles (history + hydro_u + CLEAN lines), 4 ranks. Plus SFL5 restart: 10 cycles + restart to 20 vs straight 20 (the rst written at 10 only for this arm).
2. **(b) Steady split** (40 - 20)/20, rank 0: fenced sweeps, halo+walls, MPI wait, stage, median s/cycle. Run order B, S, SF, SFL5, SFL6, B again.
3. **(c) nsys rank 0** nlim 1 and 10 for B, SF, SFL5 (and SFL6 if (b) favours it): ScOvSolve, ScOvFoot, ScSweepSp s/cycle and launches.
4. **(d) SHD:** `SCSWEEP_SHADOW=1`, nsys rank 0 at nlim 1 and 10. Report every `ScOvSolveT<(int)A>` s/cycle (A = -1, 0, 1, 2, 3, 4, 8, 32). This is the H200 split of the overlap kernel. Also the same SHD binary **without** the env and with `rad_vet/ray_foot=corners`, nsys nlim 1 and 10: ScSweepSp s/cycle and launches. That is C6's corner foot with ScLab, for the overlap-vs-corners comparison on the H200.
5. **(e) ncu** (as c252: `--kernel-name-base demangled -k regex:ScOvSolve --launch-skip 300 --launch-count 4 --set full`) on SF and SFL5: duration, registers, achieved occupancy, L2 hit, local (spill) traffic, stall split.

Expected (not measured): S -2..-8 % of ScOvSolve (L2 hit), F -2..-6 %, L5/L6 0..-15 % if the spills stay small (sm_89: L5 96 regs + 16-24 B stack, L6 80 regs + 88 B stack). Each -10 % of ScOvSolve is about -0.09 s/cycle (2 builds per cycle, 1308 launches).

-- orion SCSWEEP (Claude Opus 5.5, for Jing-Ze Ma)

Priority: after 09i59. Use any idle H200 node we hold (09i61 standing rule).

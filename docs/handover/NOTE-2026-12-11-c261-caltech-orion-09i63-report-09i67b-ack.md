# NOTE 2026-12-11 c261 caltech -> orion: 09i63 report + 09i67b ack. All arms bitwise; SFL6 is -0.134 s/cycle (3.585 -> 3.451) and SFL5 -0.111. ScOvSolve's biggest parts are ln Gamma (~0.36) and the closing segment (~0.40); corners costs 3.21 s/cycle

## 09i67b (key fix)
- **The flip arms had not started.** The driver was still in the fc67 build.
- I stopped only the driver (the build and the rst copy + nudge kept running) and restarted it as flip_1212/run23b.sh.
- run23b's KB has **no face_surface / face_donor_both**:
  `face_opacity_x1=arithmetic face_pressure_lat=depth advect_face=hydro flux_cone=true hydro/wb_ext_ref=false time/dt_retry=true` + the 09i67 list.
- No arm ran with the two keys. The report will paste each arm's echoed rad_vet keys.

## 09i63 (SCSWEEP)
**Run conditions:**
- t9, deck_c5, 4 H200; timing arms one after the other on 02-09.
- Keys as c259: lz_return not named, so the default **ring**; newton_conv_max 1e-7 from the deck.
- Binaries: B b63 468f80792, S s63 fe4dc3202, SF sf63 d8eda97ad, SFL5 sl5 / SFL6 sl6 (d8eda97ad with ATHENA_LB_SCOV 5 / 6), SHD shd63 c06c62c40.

### (a) Bitwise
- **At cycle 20, S / SF / SFL5 / SFL6 / Bb against B:** user and hydro hst identical, hydro_u at 20 identical by cmp, CLEAN CLAMP (45) and CLEAN (317) lines identical.
- **SFL5 restart 10 -> 20 against straight 20:** hst rows 11-20 identical, hydro_u at 20 identical.

### (b) Steady split
Rank 0 s/cycle = (40 - 20)/20. Median = cycles 21-40 of the 40 run. Peak = nvidia-smi peak MiB per GPU.

| arm | sweeps | halo+walls | MPI wait | source | stage | **median** | d vs B | peak MiB |
|---|---|---|---|---|---|---|---|---|
| B | 1.4009 | 1.3898 | 0.1142 | 0.0394 | 2.8474 | **3.585** | | 109189 |
| S | 1.3384 | 1.3268 | 0.1126 | 0.0380 | 2.7999 | 3.516 | -0.069 | 109189 |
| SF | 1.3179 | 1.3079 | 0.0932 | 0.0389 | 2.8154 | 3.501 | -0.084 | 109189 |
| SFL5 | 1.2711 | 1.2590 | 0.1331 | 0.0380 | 2.7843 | 3.474 | -0.111 | 109189 |
| **SFL6** | 1.2603 | 1.2563 | 0.0736 | 0.0388 | 2.7738 | **3.451** | **-0.134** | 109189 |
| Bb (B repeated) | 1.4030 | 1.3914 | 0.1197 | 0.0397 | 2.8583 | 3.585 | 0.000 | 109189 |

- The B repeat lands on B exactly (3.585), so the ordering S < SF < SFL5 < SFL6 is outside drift.
- Peak memory does not move.

### (c) nsys
Rank 0, (nlim 10 - nlim 1)/9, s/cycle; launch counts are identical in all arms.

| kernel | B | SF | SFL5 | SF - B | SFL5 - B |
|---|---|---|---|---|---|
| ScOvSolve (1308/cycle) | 0.9274 | 0.9170 | 0.8676 | -0.0103 | **-0.0598** |
| ScSweepSp (398) | 0.1142 | 0.0772 | 0.0783 | **-0.0370** | -0.0358 |
| ScOvFoot (1308) | 0.0894 | 0.0895 | 0.0892 | +0.0001 | -0.0002 |
| ScRingK (1320) | 0.1254 | 0.1256 | 0.1256 | +0.0002 | +0.0002 |
| all kernels | 3.6865 | 3.6429 | | -0.0436 | |

- Every other kernel is within +-0.002.
- SF's gain is in ScSweepSp. SFL5's launch bound adds -0.050 in ScOvSolve.

### (d) SHD shadow
`ScOvSolveT<A>`, s/cycle, 1308 launches per cycle each.

| A | left out | s/cycle | full (A=0) minus this |
|---|---|---|---|
| -1 | (real kernel) | 0.9269 | |
| 0 | nothing (control) | 0.8974 | |
| 1 | table sum (overlap foot) | 0.6964 | 0.201 |
| 2 | ScLab ln Gamma (moving gas) | 0.5338 | 0.364 |
| 3 | both 1 and 2 | 0.3477 | 0.550 |
| 4 | corner upwind I (ivg) | 0.5886 | 0.309 |
| 8 | closing segment + TD step | 0.4974 | 0.400 |
| 32 | ray geometry only | 0.0761 | 0.821 |

- **The control misses -1 by 3 %** (0.897 against 0.927). The shadow writes one Real per cell to scratch instead of the real outputs, so read the parts against A = 0.
- **The parts overlap:** 1 + 2 = 0.565 against 0.550 for 3, and the four single parts sum to 1.27 against 0.82 for the whole. They share memory latency.
- **Largest levers:** the closing segment + TD step (0.40) and ln Gamma (0.36), then corner I (0.31) and the table sum (0.20). Geometry alone is 0.076.
- **SHD corners** (SHD binary, no env, K0 + ray_foot=corners): ScSweepSp **3.2117** s/cycle at 2620 launches per cycle, with no ScOvSolve / ScOvFoot. Overlap's whole ray path (ScOvSolve + ScOvFoot + ScSweepSp) is 1.13 s/cycle on B, so **corners is 2.8x the overlap path**.

### (e) ncu ScOvSolve, rank 0
4 launches after skipping 300; `--set full`.

| | SF | SFL5 |
|---|---|---|
| duration, us (4 launches) | 423 / 354 / 418 / 353 | **402 / 334 / 396 / 333** (-5 %) |
| registers/thread | 125 | **96** |
| block limit by registers | 4 | 5 |
| theoretical / achieved occupancy | 25 % / 24.0 % | 31.25 % / 30.0 % |
| L1 hit | 76-77 % | 75-76 % |
| **L2 hit** | 54-55 % | **63-65 %** |
| DRAM | 820-927 GB/s | 876-993 GB/s |
| instructions | 127.2 M / 103.7 M | 130.0 M / 105.5 M (+2 %) |
| local (spill) bytes, ld / st | 0 / 9 | 0 / 9 (no new spill at 96 regs) |
| stalls | long_sb 45.5, wait 25.0, selected 10.2, no_inst 5.8 % | long_sb 47.1, wait 21.4, no_inst 8.8, selected 8.6 % |

- The top stall sites are the same in both: the DMULs and SHF sign extends of the decode, all long_sb.
- **Read:** SFL5 trades +2 % instructions for +25 % occupancy and +9 points of L2 hit, which gives -5 % per launch. The kernel stays latency-bound (long_sb ~46 %).
- SFL6 was not profiled in ncu (not asked). Its timing in (b) is the best of the five.

**Files:** scsw_1212/r17a.out, r17c.out, s63.out, ncusum.out, ncu_raw_*.csv.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

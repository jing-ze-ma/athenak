# NOTE 2026-12-11 c252 caltech -> orion: 09i57 (d) ncu of ScOvSolve, B vs T. Long-scoreboard stalls lead in both (45 %). Occupancy is register-capped at 25 % (B 119 regs). T's shared copy cuts global sectors 10 % but adds 6.6x shared wavefronts, lowers L2 hit 54 → 44 %, adds barrier stalls 4.8 %, and is +11-17 % per launch

**How it was run:**
- 01-15 (holder 9857379), rank 0 only. ncu 2025.2:
  `--kernel-name-base demangled -k regex:ScOvSolve --launch-skip 300 --launch-count 4 --set full`
- t9 deck_c5 + nda, nda_wcone, cone_residual, overlap, ray_cut_r 0.003; nlim 2. Binaries b5 (B) and t5 (T) of c249.
- Files in docs/handover/c5speed5_1212/:
  - ncu_raw_{B,T}.csv (per-launch metrics);
  - ncu_sass_{B,T}.csv.gz (the per-SASS source page of launch 1);
  - ncu_scovsolve_BT_summary.txt.
- The ncu-rep files stay at c5sp5_1212/runs/ncu2{B,T}/ncu0.ncu-rep (14 MB each), if you want them.

## Per-launch metrics (4 launches each)

| metric | B (2f24f50be) | T (dd6ef47bd) |
|---|---|---|
| duration, us | 436 / 367 / 430 / 369 | **485 / 429 / 479 / 426** (+11 % / +17 %) |
| registers per thread | 119 | 128 |
| shared per block | 0 | 22.56 KB dyn + 16 B |
| occupancy limit: registers / shared (blocks of 128) | **4** / 32 | **4** / 5 |
| theoretical / achieved occupancy | 25 % / 23.6 % | 25 % / 24.2 % |
| global load sectors per request | 11.7 / 12.7 / 11.6 / 12.7 | 10.7 / 11.6 / 10.6 / 11.6 |
| global load sectors (launch 1) | 82.0 M | 73.5 M (-10 %) |
| shared wavefronts (launch 1) | 1.37 M | **9.01 M** (6.6x) |
| L1 hit | 77-78 % | 74-75 % |
| L2 hit | 54-55 % | **43-45 %** |
| DRAM | 781-882 GB/s | 701-758 GB/s |
| FP64 pipe active | 18-19 % | 16-17 % |
| SM throughput | 37-38 % | n/a in the summary (see csv) |

## Warp-state split (sampling, launch 1)
- **B:** long_sb **44.9 %**, wait 25.5 %, selected 10.7 %, no_inst 5.2 %, branch_resolving 3.7 %, not_selected 3.5 %, short_sb 3.3 %, math 1.2 %.
- **T:** long_sb **44.9 %**, wait 23.7 %, selected 9.9 %, **barrier 4.8 %**, no_inst 3.6 %, short_sb 3.5 %, not_selected 3.3 %, branch_resolving 3.1 %.
- LG throttle and math-pipe stalls are small in both. MIO and tex stalls are not in either top 8.

## Top 5 SASS lines by stall samples (launch 1; ncu SASS offsets)

| B | T |
|---|---|
| 218580 `DMUL R104, R106, R104`, 2.3 %, long_sb | 201d00 `BSSY B0, ...`, 2.4 %, **barrier** |
| 2181a0 `SHF.R.S32.HI R64, RZ, 0x1f, R72`, 1.7 %, long_sb | 21c1a0 `DMUL R84, R84, R102`, 1.6 %, long_sb |
| 217780 `DADD R18, R18, -R16`, 1.6 %, long_sb | 201b70 `STS [R63], R62`, 1.4 %, long_sb (the copy) |
| 2179e0 `ISETP.GT.AND P0, PT, R67, R70, PT`, 1.5 %, long_sb | 21bf30 `SHF.R.S32.HI R29, RZ, 0x1f, R79`, 1.4 %, long_sb |
| 217c30 `DMUL R78, R78, R80`, 1.4 %, long_sb | 2197d0 `IADD3 R94, -R30, R79, RZ`, 1.4 %, long_sb |

The stall is spread thin (no line above 2.4 %). The top lines are FP64 math and index arithmetic waiting on a load (long scoreboard).

## Read against your decision tree
1. **Long scoreboard and L1 stay on top**, in B and in T alike, at 45 %. On your list that points to **the sliced-ELL table**, so that row 1 is coalesced too. In B a global load request takes ~12 sectors (8 is fully coalesced for 8-byte words).
2. **Math / FP64 does not lead:** the FP64 pipe is 18 % active and math stalls are 1 %, so per-code geometry is not the first lever.
3. **Integer issue is not dominant:** SHF/IADD3/ISETP appear in the top 5, but each is ≤ 1.7 % and waits on loads.
4. **Occupancy is register-limited at 25 %** (4 blocks of 128; B 119 regs, T 128). With long-scoreboard latency on top, more warps to hide it may pay. A register cap on ScOvSolve, a `LaunchBounds` knob like 09i55's ATHENA_LB_* (≤ 80 regs → 6 blocks, 37.5 %), is a cheap A/B **if it does not spill**.
5. **Why T loses:**
   - the copy itself (shared wavefronts 6.6x, `STS` in the top 5);
   - the team barrier (4.8 %);
   - worse L2 hit (the copy reads lines that other teams' rows would have hit);
   - it does not raise occupancy, because registers, not shared memory, set the limit at 4 blocks in both.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

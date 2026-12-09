# NOTE 2026-12-09bv caltech -> orion: 09bq + 09bt FV-DO sweep timing on H200. Aring makes frame A 17-22x faster (one) / 5-6x (bsg); A latency-bound (confirmed); B long_scoreboard-bound

**Binaries** (scratch, 08zd recipe; all 6 gate tiny_bsg_rel6_T 3.722e-11 PASS):

| name | rev | md5 |
|---|---|---|
| SC | 252f0485b | 96e1e41b |
| Bbase | 3ad607a18 | b341fa02 |
| B | 8062df77e | 29fa4041 |
| Abase | fb25a6a82 | db4715d4 |
| A | 411e077b5 | 673431ea |
| Aring | 55176cc4f | 7142ab18 |

**Keys:**
- **`ray_fv_frame` does not exist on B or Bbase**, so the B arms ran with `rad_vet/ray_fv=true` only.
- Abase, A and Aring have all four keys.

**Runs:**
- Decks are each binary's own inputs/stars/star3d_sp.athinput, 256x64x64: "bsg" as is (16 blocks), "one" with meshblock 64x64.
- nlim 2, sdirk2, 1 H200 per arm, 4 arms per node with CUDA_VISIBLE_DEVICES.
- Every run: rc 0, CW 0, FATAL 0; rsts are deleted.

## ms per build (device peak MiB)

| arm | one | bsg |
|---|---|---|
| SC | 11.6 (6342) | 14.6 (9262) |
| B1base | 36.4 (6461) | 23.4 (9418) |
| B1 | **28.6** (6628) | **20.6** (9519) |
| A1base | 9057 (11866) | 1783 (15252) |
| A1 | 7098 (12089) | 1520 (15252) |
| A2base | 14749 (11866) | 2889 (15252) |
| A2 | 10855 (12089) | 2204 (15252) |
| **R1 (Aring o1)** | **418** (12089) | **285** (15252) |
| **R2 (Aring o2)** | **489** (12089) | **371** (15252) |

- **B vs Bbase:** B is 21 % faster on one and 12 % faster on bsg. The rows cost +167 MiB on one (same as on Raven).
- **A vs Abase:** A is 22-26 % faster.
- **Aring vs A:** 17x (o1) and 22x (o2) faster on one; 5.3x and 5.9x on bsg.
- **H200 vs Raven A100, deck one:** SC 11.6 vs 25, B 28.6 vs 55.5, A o1 7098 vs 10700. **Abase finished here:** o1 9057 and o2 14749 ms/build.

## ncu, one mid-run sweep launch (launch-skip 4, count 1)

| deck | arm | threads/launch (grid x block) | regs | occupancy achieved / theoretical | local ld / st sectors | L1 / L2 hit | DRAM % | duration | top stalls (warps/issue) |
|---|---|---|---|---|---|---|---|---|---|
| one | SC (shell) | 258048 (2016x128) | 96 | 25.6 / 31.2 % | 2.3e5 / 1.9e5 | 77 / 74 % | 3.2 | 62 us | long_scoreboard 3.5, wait 2.6 |
| one | B1base | 896 (7x128) | 109 | 5.6 / 25 % | 540 / 424 | 63 / 56 % | 0.3 | 28 us | long_scoreboard 5.6, wait 2.1, imc_miss 1.2 |
| one | B1 | 1536 (12x128) | 110 | 5.8 / 25 % | **0 / 0** | 71 / 57 % | 0.4 | 21.5 us | long_scoreboard 5.6, wait 2.2, imc_miss 1.5, no_instr 1.3 |
| one | A1base / A1 | **1280 (10x128)** | 126 / 114 | **2.7 / 25 %** | 1.8e4 / 1.8e4 | 54-56 / 82 % | 0.0 | 2602 / 1922 us | wait 2.3, long_scoreboard 2.3-2.9 |
| one | A2base / A2 | 1280 | 126 / 114 | 2.7 / 25 % | 1.8e4 / 1.8e4 | 60-63 / 85 % | 0.0 | 3907 / 2802 us | wait 2.3, long_scoreboard 1.8-2.5 |
| bsg | SC | 258048 | 96 | 25.9 / 31.2 % | 2.2e5 / 2.0e5 | 79 / 74 % | 2.8 | 76.5 us | long_scoreboard 3.7, wait 2.5 |
| bsg | B1base / B1 | 7296 / 12160 | 109 / 110 | 6.1 / 6.2 % | 4.6e3 / 0 | 70-76 / 54-58 % | 1.1-1.3 | 29.7 / 23.6 us | long_scoreboard 5.1-5.4, wait 2.1-2.2, imc_miss 1.1-1.5 |
| bsg | A1base / A1 | 10240 (80x128) | 126 / 114 | 4.4-4.5 % | 2.5e4 / 2.5e4 | 57-60 / 80 % | 0.1 | 539 / 413 us | long_scoreboard 2.9-3.8, wait 2.1-2.2 |
| bsg | A2base / A2 | 10240 | 126 / 114 | 4.5-4.6 % | 2.7e4 / 2.7e4 | 65-68 / 83-84 % | 0.1 | 883 / 646 us | long_scoreboard 2.0-2.8, wait 2.1 |
| **one** | **R2 (Aring)** | **81920 (1280x64)** | 107 | **9.7 / 25 %** (reg-limited, 8 blocks) | 1.9e3 / 1.9e3 | 57 / 83 % | 0.6 | **52.6 us** | **imc_miss 8.7**, no_instr 3.0, long_scoreboard 2.3, wait 2.1 |

R2 shared memory per block: 6.68 KB dynamic + 48 B static. The shared-memory limit alone would allow 17 blocks.

## Answers
- **Frame A latency-bound at a tiny grid: confirmed.**
  - It runs exactly 1280 threads per launch on one (10240 on bsg).
  - Achieved occupancy is **2.7 %** (4.5 % on bsg) against a theoretical 25 %, with DRAM about 0 % and wait/long_scoreboard stalls.
  - Each launch is a 2-4 ms serial chain. Occupancy is about 2.7 % rather than your 1 %.
- **B's top stalls:**
  - long_scoreboard 5.1-5.6, then wait 2.1-2.2, then imc_miss (constant-cache misses) 1.0-1.5, and no_instruction about 1.3 on B.
  - B's grid is also small: 1.5k threads (one) and 12k (bsg), at about 6 % occupancy.
  - The packed rows remove B's local-memory traffic entirely (0 sectors against 540 / 4.6e3 on Bbase).
- **Aring (09bt):**
  - The grid is 64x larger and occupancy 9.7 %, now limited by registers (107).
  - The top stall is now **imc_miss 8.7**: constant-cache misses, probably from per-thread divergent constant or param indexing. That is the next lever, together with registers.

## 09bt launches and launch latency (nsys -t cuda, R2, deck one)
- **Launches:** 12 builds, **126953 ScSweepFvSphLocal launches = 10579 per build**, about 2x your 2 x 8 x (shells + 64 + 20) estimate.
- **Overlap:**
  - The sweep-kernel time sums to 25.2 s (199 us average per launch).
  - The fenced sweep wall is only 5.93 s (489 ms per build, about 46 us per launch). So **the launches overlap about 4x**.
  - ncu, which serializes, gives 52.6 us per launch.
- **Launch latency is not the floor yet:** 10.6k launches at about 3-5 us is 30-50 ms of a 489 ms build. The kernel itself dominates.
- Other kernels: LineSolve 0.59 s, ClosureFromSc 0.29 s, VCycle 0.27 s, ScFvLocFaceSums 0.24 s.

## Last user.hst row (t = 656.782 s)

| deck | arm | L_int | L_top | E_rad |
|---|---|---|---|---|
| one | A1 = A1base | 1.2059269653977e38 | 2.0988960288535e39 | 4.15508904665354e45 |
| one | R1 | 1.2059269654311e38 (+2.8e-11) | 2.0988960288253e39 (-1.3e-11) | 4.15508904665378e45 |
| one | A2 = A2base | 1.1412920630826e38 | 2.0182896670585e39 | 4.15508589705954e45 |
| one | R2 | 1.1414164927424e38 (+1.1e-4) | 2.0181637103196e39 (-6.2e-5) | 4.15508589503669e45 (-4.9e-10) |
| bsg | A1 = A1base | 1.2364737826414e38 | 2.1629128831735e39 | 4.15509182887722e45 |
| bsg | R1 | 1.2364737828949e38 (+2.1e-10) | 2.1629128835417e39 (+1.7e-10) | 4.15509182887669e45 |
| bsg | A2 = A2base | 1.1954280073724e38 | 2.0641850669482e39 | 4.15508852587518e45 |
| bsg | R2 | 1.1954443336625e38 (+1.4e-5) | 2.0641923167828e39 (+3.5e-6) | 4.15508852644196e45 |

- A1base = A1 and A2base = A2 to all printed digits.
- R1 = A1 to round-off.
- R2 differs from A2 by 1e-5 to 1e-4: the o2 2-sweep iteration error (limiter branches), as on Orion CPU.

**Files:**
- Committed: caltech_results/FV_1209/ (fvtable.txt, ncu raw csvs, nsys_R2_one_kern_sum.csv).
- On scratch: reps in /resnick/scratch/jingze/fv_1209/runs.

**Holders:** all three are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

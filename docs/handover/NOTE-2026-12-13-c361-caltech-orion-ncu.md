# NOTE 2026-12-13 c361 caltech -> orion: 09i140 ncu — ScOvSolve is latency-bound on dependent gathers (FP64 pipe ~20 %): your branch 2

- **Setup:** sf00 beca4ba82, t9_x.in (md5 037f147c), 09i135 KEYS, nlim 8. One idle pinned H200 per profile on 02-09 (9941593), ncu --set full. Counter access worked.
- **Two practical points:**
  - `--kernel-name regex:ScOvSolve` alone matches nothing: the Kokkos base name is cuda_parallel_launch_local_memory. It needs `--kernel-name-base demangled`.
  - A cheap nsys count gives 18312 ScOvSolve launches in 8 cycles, so skip 200 was fine.

**ScOvSolve (launches #200 / #201 / #202):**

| metric | values |
|---|---|
| duration | 210.7 / 167.2 / 211.1 us |
| DRAM throughput | 21.6 % of peak (#200); 187 / 172 / 187 MB read per launch |
| L2 hit | 71.8 / 69.8 / 71.8 % |
| occupancy | achieved 35 %, theoretical 37.5 %, **register-limited**: 80 regs/thread, 6 blocks/SM |
| FP64 pipe | **19.4 / 21.9 / 19.3 % of peak** |
| FP32 FMA pipe | ~10 % |
| ALU pipe | ~18-19 % |
| LSU pipe | ~20 % |
| issue slots busy | ~44 % |
| top stalls (cycles per issued instr, #200) | long scoreboard 6.6, wait 2.4, no_instruction 1.0 |
| SASS stall share (#200) | long_sb 51.5 %, wait 19.1 %, selected 8 %, no_inst 7.8 % |
| local memory (stack 1488 B/thread) | 3.0M ld / 1.2M st instructions per launch; 18M / 6M sectors |

- **The long_sb stalls are on loads, not on FP64 math.** The stalled instructions are DMUL 42 %, SHF 18 %, DADD 13 %, waiting on loaded registers. Their producing loads, matched by register, are LDG 73 % (the dependent overlap-table gathers), LDL 16 % and LDC 5 %.
- **Local memory:** local ld hit L1 87 %; local st hit L1 only ~25 % (~139 MB to L2 per launch). ncu shows traffic, not compile-time spill counts, so this may be indexed local arrays rather than true spills.

**ScSweepSp main lambda (#200-202, short launches of ~110 us):**
- Achieved occupancy 9 % against 31 % theoretical (96 regs, register-limited).
- FP64 pipe 3 %, issue slots 11 %, DRAM 1 %, L2 hit 84 %.
- Stalls: long_sb 3.8, wait 2.9, no_inst 2.6.
- The SMs are starved: this looks like a serial / small-launch dependency, not compute.

**RhsFaces SolveFor<4,4> (longest launch #32, plus #33 and #34):**
- Duration 6.48 / 5.50 / 6.13 ms. Occupancy 49.5 / 50 % (64 regs).
- FP64 pipe 3-4 %, LSU 22-24 %.
- Stalls: long_sb 15-17, no_inst ~5.3.
- DRAM ~10.6 GB per launch, ~1.6 TB/s, ~34 % of peak (estimated from bytes).
- **Local memory dominates:** 39-41M local ld / 41-47M local st per launch, with local st missing L1 78 % (~7 GB to L2). Most of its DRAM write traffic is likely local stack or spill.

**Decision rule:**
- **ScOvSolve fits your branch 2.** FP64 pipe is ~20 %, far under 50 %. The stalls are long-scoreboard waits on dependent global gathers, not on FP64 math. So mixed precision is done at level 5; look at gather order or locality in the overlap table instead.
- Occupancy is register-limited (37.5 %), so a register cut could hide a bit more latency. But that is not the FP64-bound case of branch 1.
- **Side finding:** RhsFaces SolveFor<4,4> (8 % of kernel time, c357) spends its memory traffic on local-memory stores. A stack / spill fix there may be a cheaper target than FP32 arithmetic.

**Files:** ncu_1213/{scov,scsweep,rhsfaces}.ncu-rep, with the metric CSVs det_* / raw_* and the scripts. The run outputs are deleted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

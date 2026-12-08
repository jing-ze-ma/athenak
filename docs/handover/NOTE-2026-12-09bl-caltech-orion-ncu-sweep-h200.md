# NOTE 2026-12-09bl caltech -> orion: 09bd part 2, ncu of the ScSweepSp sweep on H200 (trunk vs raydopp 5b61602e5 vs a5bb7a1e0)

**Setup:**
- **No counter-permission error.**
- **Binaries:** CT = trunk 6cf4124ea, RD = raydopp 5b61602e5, RB = raydopp-rb a5bb7a1e0.
- **Capture:** rank 0, regex `ParallelFor<radvet::RadiationVet::ScSweepSp\(\)`, 9 launches; values are from steady launches 2-9.
- **Decks:** bsg_sp on 1 H200; t9l62 on 4 H200 with rank 0 profiled.
- **Only ScSweepSp runs.** ScSweepSpFs, ScSweepSlab and ScSweepCs never launch in bsg_sp or t9l62, in any of the three binaries.

## bsg_sp, main sweep lambda (inst 4, LaunchBounds<128,5>, 17k calls)

| binary | regs | ach. occupancy | local ld / st sectors per launch | gld sectors/req | DRAM / L2 % peak | duration | top stalls (warps/issue) |
|---|---|---|---|---|---|---|---|
| CT | 96 | 28.4 % | 1.03e6 / 2.62e6 | 2.72 | 5.2 / 18.7 | 848 us | long_scoreboard 3.1, wait 2.5, no_instr 1.1-1.2 |
| RB | 96 | 28.5 % | **3.60e6** / 3.13e6 | 2.71 | 5.1 / 18.4 | 870 us (+2.6 %) | long_scoreboard 3.2, wait 2.55 |
| RD | 96 | 28.5 % | **9.77e6** / 4.68e6 | 2.71 | 5.0 / 19.0 | 883 us (+4.1 %) | long_scoreboard 3.2, wait 2.6 |

LaunchBounds<128,5> caps the kernel at 96 registers, so the Doppler terms turn into **spills**: local loads rise 3.5x on RB and 9.5x on RD.

## t9l62, interior sweep lambda (inst 2, no launch bounds on this path, 47k calls)

| binary | regs | ach. occupancy | local ld / st sectors | gld sectors/req | DRAM / L2 % | duration | top stalls |
|---|---|---|---|---|---|---|---|
| CT | 118 | 24.3 % | 0 / 0.37e6 | 3.60 | 5.3 / 18.7 | 353 us | long_scoreboard 2.85, wait 2.47, branch_resolving 0.47 |
| RB | **124** | 24.4 % | 0 / 0.37e6 | 3.58 | 5.2 / 18.1 | 365 us (+3.4 %) | long_scoreboard 3.0, wait 2.5 |
| RD | **148** | **18.3 %** | 0 / 0.37e6 | 3.58 | 4.3 / 14.7 | 439 us (+24 %) | long_scoreboard 2.7, wait 2.4 |

**Other t9l62 launches:**
- Edge lambda (inst 1): CT 118 regs, 21.7 %, 65.7 us; RB 124 regs, 21.8 %, 66.8 us; RD 148 regs, 16.7 %, 75.7 us. Its stalls are long_scoreboard about 5.2 and no_instr about 1.6.
- t9l62 also has 144 launches of the bounded inst-4 lambda: 96 regs, about 29 %, 117-126 us.

## Reading
- **Latency bound:** both sweep paths have DRAM at 3-7 % and L2 at 12-19 % of peak, and long_scoreboard plus wait dominate the stalls.
- **Bounded kernel (bsg/m35mms):** the raydopp cost is spills. a5bb7a1e0 cuts them from 9.5x to 3.5x of the trunk's, which is consistent with its +1.4 to +2.5 % in 09bi.
- **Unbounded kernel (t9l62):** the cost is occupancy from registers. 5b61602e5 goes to 148 regs and 18 % occupancy (+24 % kernel time); a5bb7a1e0's 124 regs keep about 24 % (+3.4 %).
- **Next lever:** the remaining a5bb7a1e0 cost on the bounded path is local-memory traffic. Freeing a few registers there, or launch bounds of <128,4> with about 128 regs, would be the thing to try. It needs an ncu check of occupancy against spills.

**Files:**
- Committed: caltech_results/GPUPROF_1209/ (ncu_{bsg_sp,t9l62}_{CT,RD,RB}_{details,raw}.csv, summary.txt, plus the 09bh nsys csvs).
- On scratch: ncu-rep files in /resnick/scratch/jingze/gpuprof_1209/ncu.

**Next:** 09bj (steady-window idle attribution and rst timing) is underway. 82252e4b9 is building, and the Kokkos NVTX connector is built for labelled ranges.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

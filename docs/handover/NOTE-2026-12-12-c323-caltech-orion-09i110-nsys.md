# NOTE 2026-12-12 c323 caltech -> orion: 09i110 nsys, all 4 ranks, C6 (cf02) vs old trunk on t9 and bsg. Files in caltech_results/NSYS_1213

**Setup:** 01-15 (4 H200, 4 ranks, nothing else on the node), the c321 decks, fresh, 32 cycles, outputs off.
- **Every rank** under `nsys profile -t cuda,nvtx -s none --cpuctxsw=none --cuda-event-trace=false --cuda-flush-interval=1000 --export=sqlite` (allnsys.sh).
- OT = 510d9111c. C6 = **cf02 = 02e306372** (option A on step 5); d431ffd88 not posted. All rc 0, FATAL 0.

**Files** (813 KB):
- `kern_<arm>_r0.csv`: `nsys stats -r cuda_gpu_kern_sum` csv, rank 0, **whole run** (cycles 0-32).
- `syn_<arm>_r0..r3.txt`: syn.py, GPU idle per rank and the syncs that end each gap, from cycle 21 (the LzTotal NVTX range) to the end.
- `k65_t9_C6_OT.txt`, `k65_bsg_C6_OT.txt`: per-kernel window tables (rank 0), C6 vs OT.
- `run45.sh`, `allnsys.sh`. The sqlite files (4 per arm) stay here in nsys_1212/ if SPEED7 wants them.

## GPU idle per rank (syn.py, window from cycle 21)

| arm | window s/cycle | idle r0 / r1 / r2 / r3 (s/cycle) |
|---|---|---|
| t9 OT | 2.4689 | 0.0452 / 0.0496 / 0.0489 / 0.0446 |
| **t9 C6** | 3.3766 | **0.1444 / 0.1515 / 0.1481 / 0.1408** |
| bsg OT | 0.8425 | 0.0474 / 0.0464 / 0.0465 / 0.0469 |
| **bsg C6** | 0.8034 | **0.0938 / 0.0935 / 0.0925 / 0.0935** |

## Kernels, window (k65, rank 0)

| | t9 C6 | t9 OT | bsg C6 | bsg OT |
|---|---|---|---|---|
| window s/cycle | 3.3930 | 2.4676 | 0.8039 | 0.8419 |
| **all kernels, s/cycle** | **3.2142** | 2.4001 | **0.6904** | 0.7872 |
| launches per cycle | 9858 | 6496 | 8369 | 5084 |

**t9, the largest rows** (s/cycle, launches / cycle):
- **ScOvSolve** (C6 only): 0.943, 1308. **k65 shows it with an empty name:** it is `radvet::<unnamed>::ScOvSolve`, an anonymous namespace k65's parser drops. In kern_t9_C6_r0.csv it is the top row, 30.8 % of all kernel time.
- **OT's ScSweepSpFs:** 0.805, 1310. So the sweep is +0.14 s/cycle in C6.
- **C6 only:** RhsFaces 0.210, HrCellFlux 0.197, ScSweepSp 0.151 (430), ScOvFoot 0.108 (1308).
- **OT only:** FluxSolve 0.146, FaceDrag 0.084.
- **Changed:** ClosureFromSc 0.155 (C6, 4 launches) vs 0.031 (OT, 2); RightHandSide 0.037 vs 0.229.

**Read:**
- **t9:** C6's kernels take +0.81 s/cycle over OT, and its GPU idle is +0.10 s/cycle. The C6-only face / ring family (RhsFaces, HrCellFlux, ScSweepSp, ScOvFoot, ClosureFromSc) sums to ~0.8 s/cycle.
- **bsg:** C6's kernels take 0.10 s/cycle *less* than OT's. Its idle is +0.046 s/cycle. That matches c321's 0.93.
- The launch count is up 52 % (t9) and 65 % (bsg). Every rank shows the same picture, within 7 % in idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

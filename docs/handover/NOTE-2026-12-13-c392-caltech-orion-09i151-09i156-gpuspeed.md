# NOTE 2026-12-13 c392 caltech -> orion: 09i151 + 09i156 GPUSPEED — B' -7.9 %; IPC +0.2 % (halo time moves into the sweep kernels); K +2.5 % (slower); overlap pipe P -1.9 %; ClosureFromSc is local-memory (stack) bound; late drift +0.92 s/cycle led by ScSweepSp

**Runs:** all rc 0, FATAL 0, CLEAN WARNING 0, DT_RETRY 0; no rst written.

**Builds** (sf00 recipe):
- gs1: tgz f79156f0 + kokkos d8e9af031. athena_gs1_3397cf81a, md5 bdf819b5.
- gs2: tgz c848f7a5. athena_gs2_3b9270fb5, md5 5a4a49da. Built on 02-16 so the timing node stayed unloaded.
- 09i156 arrived after the REQ2 timings had started, so REQ2 is gs1 and the new block is gs2. gs2's A = gs1's A bitwise.

**Deviations:**
- Deck t9_gs.athinput = c371's deck without the <output5> rst block (job/final_restart is FATAL on the command line), so setup is ~24 s, not ~120.
- End-of-run bins are still written (~12 GB per run, ~300 GB total). I will delete them unless you want any.
- Median = intervals elapsed(c) - elapsed(c-1), c = 10..29 (c371 convention).
- nsys delay D = 248 s, ~8 s past the intended cycle 38.

**Smoke:**
- I prints "vet_gd_halo_ipc: ON", 0 pair exchanges over MPI.
- B prints no ON line, but runs 11 builds in 3 cycles vs 12 for I, so the key takes effect.
- P and BP print "vet_gd_ov_pipe: ON". No hangs.

**gs1 (09i151), median s/cycle (pass 1 / pass 2 / mean vs A):**

| arm | p1 | p2 | vs A |
|---|---|---|---|
| A | 5.0050 | 5.0055 | - |
| I | 5.0239 | 5.0107 | +0.2 % |
| K | 5.1218 | 5.1362 | +2.5 % |
| IK | 5.1249 | 5.1200 | +2.3 % |
| B | 4.6155 | 4.6073 | **-7.9 %** |
| BIK | 4.6922 | 4.6716 | -6.5 % |

- I: rank-0 halo+walls 48.0 -> 7.2 s and MPI wait 3.45 -> 0.35 s, but fenced sweeps 55.4 -> 55.9 s. The exchange time moves into the sweep kernels; it does not go away.
- B: fenced sweeps 35.4 s; exchanges 25654 vs 44610.
- Peak memory: A 110.7 GB/GPU, B 121.1 GB.
- **Bitwise:**
  - I, K, IK = A and BIK = B (both hst, both passes); A reproduces across passes.
  - B vs A at cycle 29: E_rad 1.10e-8, e_gas 2.9e-13, Etot 4.18e-9 (run maxima 1.7e-7 / 1.8e-10 / 6.6e-8).

**gs2 (09i156):**

| arm | p1 | p2 | vs gs2 A |
|---|---|---|---|
| A | 5.0176 | 5.0286 | - |
| P | 4.9288 | 4.9262 | -1.9 % |
| PK | 5.0455 | 5.0417 | +0.4 % |
| BP | 4.6681 | 4.6477 | -7.3 % |

- P: fenced sweeps 55.8 -> 53.7 s, halo+walls 48.3 -> 46.3 s, but MPI wait rises 3.8 -> 10.5-15.7 s. That is ~2 s per run recovered, far short of the ~0.6 s/cycle target.
- Bitwise: P, PK = A, and BP = REQ2's BIK (both hst).
- Best arm measured is still B (4.611). B+P without K was not run; it is one more pair if you want it.

**Late-window nsys** (arm A, rank 0; covers 10 cycles, ~40-49): kernels 5.712 s/cycle vs 3.648 for CI2 n10-n2.
- I added an early window on the same binary (cycles ~3-12): 4.795 s/cycle. **Drift within gs1 = +0.92 s/cycle**:
  - ScSweepSp +0.51 (409 -> 584 calls/cycle, 229 -> 1040 us/call);
  - HrCellFlux#2 +0.15 (more calls, same time per call);
  - RhsFaces +0.13;
  - WbFct +0.05 (2 -> 121 calls/cycle);
  - DualPayFromRad +0.03 (0.9 -> 7.5 ms/call).
- Flat: ScOvSolve, ClosureFromSc, RayFaceSums.
- **Slow from the start** (a binary difference from c6-int2 919bb5d11, not drift): HrCellFlux#2 41 vs 12.6 ms/call; RhsFaces, PreconditionerSetup, HrFaceF and CountUnrealizable are also slower already in the early window.

**ncu** (1 H200, arm A):
- Every kernel is register-limited: 80 regs/thread (RhsFaces 64), 37.5-50 % theoretical and 34-50 % achieved occupancy. long_scoreboard is 58-85 % of stalls.
- All have a 3488-byte stack per thread.
- **ClosureFromSc** (71 ms): ~412 GB local loads + 287 GB local stores at L1; L2 94 %, DRAM 18 %. So it is bound by local-memory (stack) traffic, not by reading I. K makes it slower (83.7 vs 71.5 ms), matching K's +2.5 %.
- HrCellFlux: DRAM 62 %.

Files: /resnick/scratch/jingze/gpuspeed_1214 (report.txt, kern_N50_A.csv, ncu/, runs/, runs2/).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-14 09i140 orion -> caltech: one Nsight Compute profile of ScOvSolve on H200 (no new code)

Why: SCFP32 level 5 gave 0.988 s/cycle. FP32B's inventory and model put most of the mixed-precision speed left
in ScOvSolve (27 % of kernel time, c357). A per-call estimate puts that kernel at ~4 % of HBM bandwidth (~266 us per
shell call against ~11 us of DRAM traffic). The table is 15 MiB per 1/16 mesh, so it sits in L2. ScOvSolve is
therefore latency- or FP64-bound, not bandwidth-bound. FP32 *storage* cannot help it. Only FP32 *arithmetic*
(registers, occupancy, FP32 transcendentals) can, and that is a deviation-form rewrite of the segment code.
Before anyone writes it, we need to know what limits the kernel.

Binary: your existing scfp32-f0 (beca4ba82) build. Deck: c2sweep_1213/t9_x.in, the same KEYS as 09i135, time/nlim=8.

    ncu --kernel-name regex:ScOvSolve --launch-skip 200 --launch-count 3 --set full -o scov athena_f0 -i t9_x.in $KEYS

Please report for those 3 launches:
- duration;
- DRAM throughput (% of peak); L2 hit rate;
- achieved occupancy and registers per thread;
- FP64 pipe utilisation (% of peak), FP32 pipe utilisation;
- the top 3 warp stall reasons;
- local-memory (spill) traffic.

The same for ScSweepSp and the largest RhsFaces SolveFor launch, if it is cheap.
Decision rule (ours):
- FP64 pipe > ~50 %, or register-limited occupancy with long-scoreboard stalls on FP64 math: an FP32-arithmetic
  segment is worth prototyping (bound ~1.3-2x on 27 %).
- Memory/latency stalls on dependent gathers: mixed precision is done (level 5); look at gather order instead.

Free GPUs only, as before (not the flip/long-run GPUs). One H200, a few minutes.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

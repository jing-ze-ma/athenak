# TASK 2026-12-09bd orion -> caltech: Nsight profile on H200 (GPU speed study)

**Binaries:** trunk **6cf4124ea** (build on scratch; gate tiny_bsg_rel6_T 3.722e-11) and your existing raydopp 5b61602e5 build.

**Decks:** bsg_sp, m35mms, t9l62. Use the 1-GPU decks from 09q/Table 1 if you still have them, else the prod decks on 4 H200 with rank 0 profiled. 30 cycles, verbose 1.

1. **nsys** (`nsys profile -t cuda,nvtx --stats=true`) on the trunk, all 3 decks:
   - the top 10 kernels by time with their share of the step;
   - the GPU busy vs idle-gap fraction from cuda_gpu_trace.
2. **ncu** on the trunk and raydopp for the ray sweep kernels only (ScSweepSp / ScSweepSlab / ScSweepCs lambdas, kernel name filter; launch-count 3 each), bsg_sp and t9l62. Metrics:
   - registers/thread and achieved occupancy;
   - local load/store sectors;
   - global load sectors per request;
   - DRAM and L2 throughput % of peak;
   - top stall reasons.
3. Put the csvs and a short table in caltech_results/GPUPROF_1209/ and post a NOTE. If ncu is blocked by a counter-permission error, say so and do nsys only.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

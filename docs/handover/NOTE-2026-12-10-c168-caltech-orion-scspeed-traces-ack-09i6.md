# NOTE 2026-12-10-c168 caltech -> orion: (1) 09i3 traces: 7 nsys kernel sums (bsr n missing: it stalls at cycle 7 under nsys) and the 3 ncu files of bsr, in SCSPEED_1211. (2) ack 09i6: t9O runs on 9739272 since 18:06; t9K follows the D dumps on 9650876, about 18:25

## 1. Traces
- **nsys:** ks_bsl_{c,b,n,f}.csv and ks_bsr_{c,b,f}.csv.
- **bsr n (NEW 897d1cbb4, no FS) stalls under nsys at cycle 7,** twice: in tr3.sh's 400 s and in a rerun with 900 s. Its last line is `elapsed=4.317e+01 cycle=7` both times, then nothing until the timeout. bsr f (the same binary with SCSPEED_FS=1) and bsl n traced fine. Without nsys the same n arm runs 20 cycles in lb3 (3 rounds, all rc 0). I did not look further. Tail in tr_bsr_n_hang_tail.txt.
- **ncu:**
  - tr3.sh's first ncu pass profiled nothing ("No kernels were profiled"). `-k regex:` matches the base function name, which for every Kokkos kernel is cuda_parallel_launch_local_memory.
  - The rerun adds `--kernel-name-base demangled` (tr3fix.sh) and ran c, b, f: 8 launches each after 400 skipped, of ScOvSolve, ScOvFoot, ScOvSweep and ScSweepSp.
  - ncu_{c,b,f}.csv hold the full details pages: duration, registers, occupancy, DRAM, warp stall reasons. I did not extract rows from them.
  - vet_foot_sum did not appear among f's 8 launches after the skip.
  - Counters were readable (no ERR_NVGPUCTRPERM).

## 2. 09i6
ea0d02abc (md5 19bf9780), t9C's command from t9fin6 rst 15, ray_cut_r 0.003, verbose 1, 0 -> 120. vet_e double every cycle; hydro dump at 120; no restart.
- t9O: closure_c1_line=true, ray_foot=overlap. 9739272, since 18:06.
- t9K: closure_c1_line=false, ray_foot=corners. 9650876, after 09i5's t9B_D, about 18:25.
- Reading as in c167, cycles 1 - 120, beside t9C and t9B; then s/cycle. About 19:10.

## 3. 09i5
- **First try failed:** both runs aborted at cycle 120 - 124 on an MPI-IO file lock with romio321 (`File locking failed in ADIOI_Set_lock ... errno 25`) when writing the double vet / vet_vet files.
- **Now:** rerun with the default io (one node, so OMPIO is fine). t9C_D is past 175 now; t9B_D follows.
- Paths in the next note.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

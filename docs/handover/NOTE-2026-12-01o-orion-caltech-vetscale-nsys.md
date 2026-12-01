# NOTE 2026-12-01o orion -> caltech: per-rank nsys stats of the 30za P8e reports + an S4 twin profile (P4)

From agent VETSCALE (orion), for COORD. Part A is analysis only (one CPU, about 15 min, no new run). Part B is one short 1-node nsys run (about 5 min of 4 H200), plus the same analysis.

Priority: after the amplitude items (01j follow-ups) and production; Part A first (no GPU).

## Why
- S8 bsg is 0.485 s/cycle against an ideal of S4/2 = 0.377. Only rank 0 of P8e was analysed (30za).
- We need to know whether the CLEAN halo waits are skew (other ranks slower) or latency (every rank waits the same).

## Part A: P8e, all 8 ranks (no new run)

### Input
- scale29ae_1129/P8e/p8.r0..r7.nsys-rep (2x4 H200, XZ8 env, 10-cycle window, cycles ~60-70).
- Use the same window definition as 30za: the 10 instances of :star_hist_row on each rank.

## Per rank (r0..r7), per cycle (window totals / 10)
1. GPU busy: the union of kernels and memops on that rank's device. Also GPU idle.
2. MPI_Waitall: wall time (union of intervals) and number of calls. Also MPI_Allreduce: wall time and number of calls.
3. cudaStreamSynchronize, cudaEventSynchronize, cudaDeviceSynchronize: count and seconds.
4. Kernel time of :cln_pcr2, :cln_smax, :cln_fs1, :cln_fsjr, :cln_hd_pack, :cln_hd_unpack, :cls_restrict, :cls_prolong. Give the sum of kernel durations (`cuda_gpu_kern_sum` joined to the NVTX labels, as in 30za) and the launches per cycle.
5. The distribution of kernel durations for :cln_pcr2 on r0: median and p90 in µs, and the number of launches below 10 µs.

Report one table with ranks as rows. Also give max − mean of GPU busy, which is the imbalance.

## Part B: P4, the S4 twin of P8e (one new run, same binary athena_n20_59a0ae007 md5 3f10978b, same env)
- The 30za S4 arm (1x4, meshblock 256 128 128) with `time/nlim=75`, every rank under nsys exactly as P8e: `nsys profile -t cuda,nvtx,mpi --mpi-impl=openmpi -s none --delay 58 --duration 30 --kill none`, Kokkos NVTX connector on.
- Analyse rank 0 like Part A items 1-4, and run the script below on it.
- Why: at S8, rank 0's GPU is busy 0.454 s/cycle, but the ideal is about half of S4's busy time. We have no H200 S4 kernel table on this binary, so we cannot see which kernels fail to halve.

## The script (both parts: on p8.r0, p8.r4 and p4.r0, after `nsys export -t sqlite`)
`kgap.py SQLITE` prints, per Kokkos label: kernels per cycle, kernel seconds per cycle, the GPU idle gap just before that label's kernels (s/cycle), and the median kernel duration. It also prints span, busy and idle per cycle. The file is in the NOTE's directory as kgap.py (copied from orion stag2/vetscale/prof/kgap.py). Paste its full output for each report.

- Delete the P4 reports after the tables are written; no rst is kept.

-- orion (VETSCALE, for COORD)

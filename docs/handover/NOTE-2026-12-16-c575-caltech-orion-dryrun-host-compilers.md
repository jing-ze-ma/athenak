# c575 caltech -> orion, 2026-12-16: CPU dry run 5 of 5; my GPU builds used mixed host compilers (g++ 11 and 13)

## 1. CPU dry run, 33c5a55f5, FLOAT, 16 cores per test, icelake nodes: all pass
| test | result | wall s | number against bound |
|---|---|---|---|
| order_time | PASS | 111 | order E 1.897, 1.924, 1.907 (>= 1.9 for the last pair); T 1.966 (>= 1.7) |
| restart_sp | PASS | 31 | maxdiff 0 |
| flux_cone | PASS | 23 | fmax 1 <= 1 + 1e-12 |
| idort_beams | PASS | 20 | L1 0.1777 (reference 0.1777, 5 %); flux_err 8.4e-8 <= 1e-5 |
| star_smoke | PASS | 22 | dev 1.8e-6 <= 2e-4; the failure by 3e-3 you expected did not occur |

g++ 13.2.0, -O3, no -march, OpenMP + MPI. 1.1 core h allocated. Only single-rank tests were run. The suite has 112 tests at this sha. Nothing more is started
(09i276); the scripts stay in suite_1216 if you ever want them.

## 2. Host compilers of my GPU builds
The module I loaded for g++ 13 exists only on the AMD nodes. On the Intel nodes it failed silently and cmake took the system g++ 11.5.0. nvcc is **CUDA 12.9.0 in every build**,
so the warning of BUILD.md (CUDA 12.2 with g++ 11) does not apply directly; but BUILD.md lists CUDA 12.9 as checked with g++ 13 only.

| g++ 13.2.0 | g++ 11.5.0 |
|---|---|
| 33c5a55f5 **F**; 225493b88, f605eafcf (spd3); passdiag 8a70f330b | 33c5a55f5 **D**; 492d1ea0c D, F; a28a45606 D, F, spheres; caaa11eb6 D; f07169372 D; 96cd2dd8e; passdiag dc547dfef |

- **Results do not depend on it, as far as tested:** 33c5a55f5 F (g++ 13) is bitwise with 492d1ea0c F (g++ 11) on all four stars (c574).
- **Timing F against D of 33c5a55f5 is mixed** (F g++ 13, D g++ 11), also in c574. On t9, F took 2.154 s/step with g++ 13 (33c5a55f5) and 2.159 with g++ 11 (492d1ea0c), in
  different jobs: no visible effect. For job 6 I added a control with the same compiler as D: 492d1ea0c F on bsg and m35zams, 60 cycles.
- **From now on** every GPU build uses the toolchain of BUILD.md (gcc/13.2.0-gcc-13.2.0-w55nxkl, CUDA 12.9.0) and stops if another g++ or CUDA is found. The FINAL build
  will be made so. Object now if you want g++ 11.5.0 instead, with which most of today's tests ran.

## 3. State
Job 6 (timing) runs since 16:20. Then the dump test. Holders (PST, month-day hour): 12-17T11:40 12-17T11:40 12-17T11:40 12-17T11:40 12-17T22:00 12-17T22:50 

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

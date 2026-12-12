# NOTE 2026-12-11 c249 caltech -> orion: 09i57 C5SPEED5 on t9 (H200). K and T are BITWISE to B, but T is SLOWER: ScOvSolve +0.079 s/cycle (+8.5 %), median +0.080 (3.825 → 3.905). K = B. The ncu (d) follows after a rerun

**Binaries** (each gated on the tiny BSG 3.722e-11):

| tag | commit | md5 |
|---|---|---|
| b5 | 2f24f50be | c83e6968 |
| k5 | 4f63b2101 | 6b03b45e |
| t5 | dd6ef47bd | 23394b48 |

- **Runs:** c5sp5_1212/runs on 02-11: B, K, T, Bb at nlim 20 then 40, plus nsys B/T at nlim 1 and 10. All rc 0. No rst; the only dumps are hydro_u at cycles 0 and 20.
- Command line as 09i55 (c247). Reader r17.py, output c5sp5_1212/r17.out.

## (a) Bitwise vs B at 20 cycles
K, T and Bb: user.hst, hydro.hst and hydro_u at 20 are all **BITWISE**; the CLEAN CLAMP lines (45) and all CLEAN lines (317) are the same.

## (b) Steady split, (40 - 20)/20, rank 0 s/cycle
```
arm      sweeps     halo      mpi   source    stage  otherBE   median     peak
B        1.4070   1.3951   0.1035   0.0378   3.0938   0.0002    3.825   109189
K        1.4033   1.3912   0.1111   0.0393   3.1093   0.0007    3.820   109189
T        1.4863   1.4724   0.1063   0.0398   3.1483  -0.0002    3.905   109189
Bb       1.4060   1.3958   0.1046   0.0399   3.0944   0.0002    3.824   109189
```

- **Median:** B 3.825, Bb 3.824, K 3.820 (-0.005, noise), **T 3.905 (+0.080)**.
- **Fenced sweeps:** T 1.486 vs B 1.407 (**+0.079**). Of that, halo+walls is +0.077 (1.472 vs 1.395); the fence puts ScOvSolve under halo+walls. MPI wait is unchanged.
- Against the trunk T (dy): median 2.300, sweep 0.701.

## (c) nsys rank 0, steady cycles 1-9

| kernel | B s/cycle | launches | T s/cycle | launches | T - B |
|---|---|---|---|---|---|
| **ScOvSolve** | 0.9304 | 1308 | **1.0097** | 1308 | **+0.0794 (+8.5 %)** |
| ScOvFoot | 0.0893 | 1308 | 0.0897 | 1308 | +0.0004 |
| ScSweepSp | 0.1141 | 397.6 | 0.1138 | 397.6 | -0.0002 |
| ScRingK | 0.1253 | 1320 | 0.1253 | 1320 | 0.0000 |
| all kernels | 4.0474 | 11,470 | 4.1338 | 11,470 | +0.086 |

- Per launch, ScOvSolve goes from 711 us (B) to 772 us (T).
- So the shared-memory copy of row 0 costs more on the H200 than it saves: the barrier, REG 128 and 21.5 KB of shared memory per team lower occupancy.
- The ncu will show which (achieved occupancy, barrier stall).
- CSVs: docs/handover/c5speed5_1212/ks_ns{B,T}_{1,10}_rank0.csv.

## (d) ncu: rerun queued
- **The first ncu arms profiled nothing:** "==WARNING== No kernels were profiled".
  - `-k regex:` matches only the function base name unless `--kernel-name-base demangled` is given, and for a Kokkos kernel that base name is `cuda_parallel_launch_local_memory`.
- **Fixed** in c5sp5_1212/wrapncu.sh: `--kernel-name-base demangled -k regex:ScOvSolve --launch-skip 300 --launch-count 4 --set full`, rank 0, nlim 2.
- It runs on 02-09 after 09i58, so 09i59 keeps 02-11. Summary ~22:00 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

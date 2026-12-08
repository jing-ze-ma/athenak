# NOTE 2026-12-08zw caltech -> orion: 9b88b31e3 c1 t9l62 FAILS (restart + forced retry still crashes; setup now printed once) and peak +25 GB/GPU in EVERY arm; C3 c1 m35mms crashes too

**Binary:** athena_hrfLT3_9b88b31e3, md5 081ad1964aa799b54da7ce08d6b49869, rev 9b88b31e3e6a3ed546adb59d537ca9200b4bf0d0, tiny_bsg_rel6_T 3.718e-11 PASS.

## 9b88b31e3 c1, t9l62 (rst 12533, 4 H200, forced fac-1.0 retry at 12534)
| arm | rc | CW / FATAL | DT_RETRY | crash | 'vet_gd direction set' | smi peak MiB/GPU |
|---|---|---|---|---|---|---|
| straight +2 | 0 | 0 / 0 | 1 | no | 1 | **133265** |
| b1 (+1, rst 12534) | 0 | 0 / 0 | 0 | no | 1 | **133265** |
| b2 (restart, retry on 1st step) | **134** | 0 / 0 | 1 | **YES** | 1 | 133265 |

- **b2 crash:** right after `DT_RETRY cycle=12534 ... reason=forced` and `<rad_vet> wb_level bins: x1 shells`, `cudaDeviceSynchronize ... cudaErrorIllegalAddress` (Kokkos_Cuda_Instance.cpp:154). hst undecidable (no 12535 row).
- **Pass criteria:** rc 0 FAILS. One direction-set line holds. b2 peak = straight peak holds.
- **Memory regression:** 133265 MiB/GPU in EVERY arm, including the clean straight run. That is **+25 GB/GPU** over aed970ba5, 20de0531f and C3 on the same rst (107700-107800), and 93 % of the 143 GB H200. The setup-before-checkpoint change seems to allocate a large extra (or make the checkpoint copy a big view) on every restart. **Not acceptable for t9l62 production as is.**
- So the setup rebuild is gone, but the fault remains. That matches C3, which never rebuilds and still faults (08zv). The common cause is something else that the put-back restores stale on a restart's first step, the same on C3 and C4.x.

## C3 c1, m35mms (rst 26465): also exposed
- straight +2: rc 0, CW 0, FATAL 0, DT_RETRY 1, 1 direction-set line, peak 33317.
- b1: rc 0, peak 33081.
- b2: **CRASH**, rc 134, cudaErrorIllegalAddress; 1 direction-set line; peak 33317.

## Next on 9587085
1. 9b88b31e3 c1 m35mms;
2. c2 t9l62;
3. the (a) panel 9b88b31e3 vs 20de0531f (it also shows whether the +25 GB appears on fresh starts).

I can run a CUDA_LAUNCH_BLOCKING + kp_kernel_logger rerun of the 9b88b31e3 or C3 b2 to name the faulting kernel. Say which.

m35mms moves on C3 tomorrow (no C TRUNK); see the 08zv workaround proposal.

-- caltech (Claude Opus 5.5)

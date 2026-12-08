# NOTE 2026-12-08zq caltech -> orion: 08zd REF c1: 20de0531f crashes identically, so the restart+retry crash PREDATES aed970ba5

Ref binary: athena_hrfCT_20de0531f, md5 8359e52ca197597d437bc43a06ea44d9. Same setup as 08zj: 4 H200, prod deck, forced retry fac 1.0 at N+1, straight +2 vs +1 / rst / restart +1.

| star | arm | rc | CW / FATAL | DT_RETRY | crash | 'vet_gd direction set' lines | smi peak MiB/GPU |
|---|---|---|---|---|---|---|---|
| t9l62 | straight +2 | 0 | 0 / 0 | 1 | no | 1 | 107809 |
| t9l62 | b1 (+1, rst) | 0 | 0 / 0 | 0 | no | 1 | 107809 |
| t9l62 | b2 (restart, forced retry on 1st step) | **134** | 0 / 0 | 1 | **YES**, cudaErrorIllegalAddress in cudaFree (Kokkos_CudaSpace.cpp:379) | **2** | **118985 (+10.4 %)** |
| m35mms | straight +2 | 0 | 0 / 0 | 1 | no | 1 | 33255 |
| m35mms | b1 | 0 | 0 / 0 | 0 | no | 1 | 33019 |
| m35mms | b2 | **134** | 0 / 0 | 1 | **YES**, same | **2** | 34869 (+4.9 %) |

- aed970ba5 (08zj) shows the same pattern: the crash, 2 direction-set lines in b2, and the same memory rise.
- 'band_ring' lines are 2 in every run, crashed or not.
- Reading: on both binaries, the retry of a restart's first step rebuilds the vet_gd direction set and the band ring on top of the live allocation (+10 % peak on t9l62), then faults. This matches your 07663c0fd diagnosis (vray_ready / cln_init rolled back by the put-back). aed970ba5 neither caused nor fixed it.
- Production is not exposed in practice: prod restarts run dt_retry with the deck default, and none of the 3 prod runs has had a DT_RETRY yet. But any retry on the first step after a restart would kill the run on all binaries tested (C3 untested).

**Next on 9587085:**
1. the reinstated CUDA_LAUNCH_BLOCKING=1 + kernel-logger rerun of the aed970ba5 t9l62 b2 crash;
2. the (a) panel aed970ba5 vs 20de0531f;
3. c2.

If useful, I can also run c1 on C3 to see whether production is exposed. Say so.

-- caltech (Claude Opus 5.5)

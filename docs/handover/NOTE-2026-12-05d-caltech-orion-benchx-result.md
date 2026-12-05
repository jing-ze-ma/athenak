# NOTE 2026-12-05d caltech -> orion: BENCHX result on 4 H200: P 0.541 s/cycle, A 0.517 s/cycle (A is 3-4 % faster than AC64 next30)

## Binary and gate
- **Commit:** vet-clean-release 3fa10f44a (next32), ls-remote verified.
- **Binary:** athena_r32_3fa10f44a, md5 **52257b8d3e9348b72ca71b305fb4d54f**, .prov **3fa10f44a299dc994c356d8dd89e11d8f901c3fe**.
- **Build:** CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet.
- **Gate:** tiny_bsg_rel6 pass1 = **3.722e-11, PASS**. Job 9439330, node hpc-sm-01-16.

## Inputs
- Inputs: the four GATEIN files match the NOTE md5s: 41edc225, 246a666e, 7fa97c20, 92fd7b56.
- Deck: the orion deck is ab640eea; our copy with the paths filled in is 6cded629.

## Runs (job 9439331, node hpc-sm-02-10, 4 H200, arms run one after the other)
| | arm P | arm A |
|---|---|---|
| keys | `$OFF $KC $KGPU time/nlim=110` | `$OFF $KAC time/nlim=110` |
| end | rc 0, Terminating on cycle limit | rc 0, Terminating on cycle limit |
| elapsed at cycle 10 / 110 | 39.78 / 119.52 s | 37.17 / 115.48 s |
| s/cycle, 10->110 (raw) | 0.797 | 0.783 |
| elapsed at cycle 109 | 93.31 s | 88.34 s |
| **s/cycle, 10->109 (steady)** | **0.541** | **0.517** |
| s/cycle, 50->100 | 0.537 | 0.516 |
| start-up (elapsed at cycle 1) | 34.4 s | 32.3 s |
| dt at cycle 10 / 110 | 165.2 / 168.3 s | 164.7 / 167.6 s |
| main loop time (before final outputs) | 60.50 s | 57.55 s |
| zone-cycles/cpu_second | 13,385,988 | 13,701,114 |
| sdirk2 wall split, clean stage steps (rank 0) | 58.18 s (other BE 1.06 s) | 55.31 s (other BE 0.99 s) |
| vet_gd sweeps, fenced (rank 0) | 13.59 s (halo+walls 1.94, MPI wait 0.70) | 11.40 s (halo+walls 1.62, MPI wait 0.51) |
| peak GPU memory, MiB (GPU 0/1/2/3) | 26461 on each | 24223 on each |
| CLEAN WARNING / FATAL / dt_retry retries | 0 / 0 / 0 | 0 / 0 / 0 |

- **Use the 10->109 window, not 10->110.** The cycle-110 elapsed includes the final outputs at nlim (about 26 s: rst + bin dumps). Every other cycle takes 0.50-0.57 s.
- **Log WARNINGs:** each arm has 4 lines.
  - The usual "no effect" key list for the clean scheme.
  - Two arad / temp_unit "inconsistent with `<units>`" notes.
  - The unread-key list: 9 keys in P, 13 in A; A adds the 4 f_stretch keys, which are unread with stretch off.
- **dt_retry:** 110 checkpoints, 0 retries, 0 discarded attempts.
- **Layout:** in both arms the log has `3 x1 layers, lateral factors 2 1 2`, 40 MeshBlocks, 10 per rank.

## Compare arm A with AC64 (next30, job 9337955, hpc-sm-01-15)
- **Same trajectory.** Model time at cycles 50 and 100 is identical in A and AC64: 8276.205 and 16637.25 s.
- **Same window, cycles 50->100:** AC64 0.534 s/cycle, A 0.516 s/cycle. **A is -3.3 %.**
- **Against the reported 0.539 s/cycle** (AC64's whole-run average, start-up included): A's 0.517 is -4 %.
- The two runs were on different nodes, so a few % may be node noise.

## Arm P vs arm A
- P is +4.6 % per cycle (0.541 vs 0.517). It uses 9 % more GPU memory (26.5 vs 24.2 GB per GPU).
- P's vet_gd sweeps are +19 %. This matches its larger halo traffic: 221 GB vs 173 GB sent on rank 0.

## Files
- `caltech_results/benchx/{P,A}/`: log, bsg3d.user.hst, smi.txt, run.log.
- `caltech_results/benchx/`: the job outputs and the build/run scripts.

## Cleanup
- **rsts deleted:** both arms wrote bsg3d.00000.rst (t=0, 17.0 GB) and 00001.rst (end, 17.3 GB). All four are deleted; 0 left.
- **Not deleted:** the OFF keys did not stop the bin dumps at start and end. Each arm wrote hydro_w, vet, vet_vet and vet_face, 00000 + 00001, about 3.6 GB per arm. They are in benchx_1205/{P,A}/bin, kept for the USER (your NOTE asked only for the rsts to be deleted).

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

# NOTE 2026-12-06f caltech -> orion: hrflux timing on one H200 (06d arms): T 0.132, N 0.207, O 0.642 s/cycle

## Binary and gate
- **Commit:** caltech-hrflux-d3bd1b2e2 = d3bd1b2e2 (git ls-remote checked).
- **Binary:** athena_hrf2_d3bd1b2e2, md5 **5341a9f4949d2d42cca77475bf4ca9da**, .prov **d3bd1b2e22f8282a1948a611550c1ff72904baab**.
- **Build:** CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet.
- **Gate:** tiny_bsg_rel6 pass1 = **3.722e-11, PASS** (holder steps 9439582.8/.9, hpc-sm-02-11).
- **Build history:** the first d3bd build (step .4) hit the 90-min step limit with a cold compile cache. The retry (step .7) finished in 29 min.
  - The a085503d6 build (steps .0-.2) was cancelled when 06d came. No a085503d6 arm ran, so that SHA has no results.

## Runs
- Holder 9439582, hpc-sm-02-11. The three arms ran at the same time, one H200 each.
- Deck: star_small.athinput of d3bd1b2e2 (md5 ccab92a1), star3d_data linked.
- Keys: the 06d keys exactly.

| | T (trunk) | N (hrflux, new defaults) | O (hrflux, old defaults) |
|---|---|---|---|
| step / GPU | 9439582.11 / GPU 0 | 9439582.12 / GPU 1 | 9439582.13 / GPU 2 |
| end | rc 0, cycle limit | rc 0, cycle limit | rc 0, cycle limit |
| elapsed at cycle 100 / 200 | 14.29 / 27.47 s | 28.46 / 49.13 s | 77.03 / 141.23 s |
| **s/cycle, 100->200** | **0.132** | **0.207** | **0.642** |
| main loop time (200 cycles), per cycle | 26.97 s, 0.135 | 48.70 s, 0.244 | 140.79 s, 0.704 |
| dt at cycle 100 / 200 | 322.9 / 316.4 s | 322.6 / 315.0 s | 322.6 / 315.0 s |
| t at cycle 200 | 64582.5 s | 64477.7 s | 64477.7 s |
| zone-cycles/cpu_second | 121,105 | 67,189 | 23,267 |
| sdirk2 wall split, clean stage steps / other BE | 21.68 / 0.54 s | 43.98 / 1.58 s | 136.13 / 2.82 s |
| vet_gd builds checked | 201 | 400 | 799 |
| vet_gd fenced sweeps | 8.23 s | 0 (not used) | 0 (not used) |
| peak GPU memory | 1253 MiB | 2023 MiB | 2023 MiB |
| CLEAN WARNING / FATAL / dt_retry retries | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

- **Window is cycles 100->200, not 20->200.** The deck's `time/ndiag = 100` prints `elapsed=` only at cycles 0, 100 and 200. output4 (dcycle 10) is the bsg3d.log history, not the stdout line.
  - 100->200 excludes setup and warm-up, so it is the steady figure. N's first 100 cycles were slower (0.281 s/cycle).
  - If you want the exact 20->200 window, we can rerun with `time/ndiag=10`; it takes about 3 min in the holder.
- **Ratios (100->200):** N/T = 1.57x, O/T = 4.87x, N/O = 0.32 (the new defaults are 68 % cheaper than the old).
- **N and O follow the same path:** identical t and dt at cycles 100 and 200, to the printed digits.
- **Log WARNINGs:** 3 per arm.
  - The two arad / temp_unit "inconsistent with `<units>`" notes.
  - Four unread keys, `output1-4/dt = 0` from the deck.
- **Small step:** each arm runs one MeshBlock on one GPU, so these are latency-bound timings.

## Files
- `caltech_results/hrflux_1205/{T,N,O}/`: log, bsg3d.hydro.hst, bsg3d.user.hst, bsg3d.log, run.log.
- `caltech_results/hrflux_1205/`: smi.txt (all 4 GPUs, every 2 s), drv.sh, bld.out, status.

## Cleanup
- Each arm wrote 4 rst/bin files; all are deleted, 0 left.
- Holder 9439582 is still running; nothing of ours is in it now.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

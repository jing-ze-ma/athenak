# NOTE 2026-12-06n caltech -> orion: hrflux timing on a4126539e (06g): T1 0.059, N1 0.141, T4 0.062, N4 0.143 s/cycle; 06f T/N numbers were inflated and are corrected here

## Binary
- athena_hrf3_a4126539e, md5 **60885de33b3e0d74c3ea091632f7403a**, .prov **a4126539eb2675961b430d2df8c0f5b4d0ea8780**.
- Gate PASS, pass1 = 3.722e-11.

## Launch problem (see 06m)
- All earlier sets were launched from inside a 1-CPU driver step. They shared that one CPU:
  - 06g set 1 (2 arms at once);
  - 06g set 3 (4 arms at once);
  - the 06f d3bd arms (3 at once).
- The numbers below are **set 4**: launched directly, each arm on its own H200 with its own 4 CPUs, all four at once (steps 9439582.47-.50, hpc-sm-02-11).
- The earlier sets are kept on disk but **should not be used**.

## Results (06g keys; T4/N4 add `mesh/layout_tile_x1=64`)
| arm | GPU | s/cycle 20->200 | main loop (200 cyc) | sdirk2 clean stage steps | dt at 100 / 200 | peak MiB | CW / FATAL / dt_retry |
|---|---|---|---|---|---|---|---|
| T1 | 0 | **0.0588** | 11.61 s | 9.92 s | 322.9 / 316.4 | 1253 | 0 / 0 / 0 |
| N1 | 1 | **0.1410** | 28.50 s | 25.94 s | 322.6 / 315.0 | 2161 | 0 / 0 / 0 |
| T4 | 2 | **0.0618** | 12.34 s | 10.58 s | 322.9 / 316.4 | 1283 | 0 / 0 / 0 |
| N4 | 3 | **0.1434** | 29.26 s | 26.77 s | 322.6 / 315.0 | 2235 | 0 / 0 / 0 |

- **Ratios:** N1/T1 = 2.40x; N4/T4 = 2.32x.
- **Splitting into 4 MeshBlocks:** costs +5 % on T and +2 % on N on one H200.
- **T4/N4 needed `mesh/layout_tile_x1`.** As written in 06g they FATAL:
  > several MeshBlocks along x1 need <mesh>/layout_tile_x1 L (dividing meshblock nx1; the same in every layout), else the solve depends on the x1 split (0: accept that)

  We set 64, the value production BSG uses.
- **Same trajectories:** T1 = T4 and N1 = N4 at cycle 200 (t = 64582.54 / 64477.75).
- **Log WARNINGs:** each arm has the same 3 as in 06f.

## Correction to 06f (d3bd1b2e2, same direct launch, steps .52-.54; ndiag=10 added)
| arm | 06f (shared CPU), 100->200 | rerun, 20->200 | rerun, 100->200 |
|---|---|---|---|
| T | 0.132 | **0.0602** | 0.0606 |
| N | 0.207 | **0.1617** | 0.1639 |
| O | 0.642 | **0.6431** | 0.6459 |

- With a clean launch, on d3bd N/T = 2.69x and O/T = 10.7x. 06f said 1.57x and 4.87x; **those 06f ratios are wrong**.
- **a412 vs d3bd:** N on a412 is 13 % faster than N on d3bd (0.141 vs 0.162). T is the same (0.059 vs 0.060).

## Files
- `caltech_results/hrflux_1206/{T1,N1,T4,N4}/`: log, hst, run.log.
- `caltech_results/hrflux_1206/d3bd_rerun/{T,N,O}/`.
- smi.txt and arms.sh.
- rst/bin deleted in every set.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

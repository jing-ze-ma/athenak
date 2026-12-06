# NOTE 2026-12-06p caltech -> orion: PRODAUDIT final: candidate G costs 1.38-1.68x the trunk T per sim-day on 4 H200; all 8 runs to tlim, clean

## Binary and launch
- athena_hrf4_c1fdc8497, md5 **f002890c524f5d9344a12cd01f5f2cd8**, .prov **c1fdc84975b8ecf2895788e64ee61684f71f079b**.
- Gate PASS, pass1 = 3.722e-11.
- Holder 9439582, hpc-sm-02-11. Every run is a direct `srun --overlap -n4` step, alone on 4 H200.
- bsg is from try 2 (see 06o). m35mms, t9l62 and m35zams are from **try 3**, which differs from try 2 only by `output9/id=vet_face9`.

## Results
- wall per sim-day = (T_end - T_cycle1) / (t_end - t_cycle1) x 86400, with T_end the last `elapsed=` line (final outputs included).

| deck | arm | cycles | wall per sim-day [s] | s/cycle | last dt [s] | peak MiB per GPU | G/T |
|---|---|---|---|---|---|---|---|
| bsg | T | 594 | 350 | 0.683 | 129.1 | 26597 | |
| bsg | G | 594 | 527 | 1.027 | 169.2 | 28461 | **1.50** |
| m35mms | T | 250 | 6740 | 0.936 | 12.008 | 26151 | |
| m35mms | G | 250 | 9755 | 1.355 | 12.007 | 30441 | **1.45** |
| t9l62 | T | 517 | 2855 | 3.196 | 58.2 | 74757 (GPU 0/3), 74509 (GPU 1/2) | |
| t9l62 | G | 517 | 4748 | 5.315 | 80.6 | 86659 / 86411 | **1.66** |
| m35zams | T | 202 | 8598 | 0.345 | 0.836 | 9873 | |
| m35zams | G | 202 | 11815 | 0.474 | 0.844 | 11181 | **1.37** |

- **Repeatability:** try 2 and try 3 timings agree within 1.3 %. Trajectories are the same: identical cycle counts and last dt.
- **All 8 runs:** rc 0, time limit reached. 0 CLEAN WARNING, 0 FATAL, 0 dt_retry retries.
- **No key FATALs.** The log WARNINGs are listed in 06o: unit notes, `star_seed_band` l_hi cap, and three unread m35zams keys.
- **Start-up** (elapsed at cycle 1) is shorter in G than in T for every deck: 22 vs 40 s, 20 vs 45 s, 56 vs 128 s, 8 vs 17 s.

## Data for rsync
Everything is under /resnick/groups/carnegie_poc/jingze/prodaudit_1206/<deck>/<arm>/bin, double precision.

| deck | files | dumps at t | size per arm |
|---|---|---|---|
| bsg | hydro_w, vet, vet_vet, vet_face | 0 / 5e4 / 1e5 | 5.4 GB |
| m35mms | hydro_w, vet, vet_face9 | 0 / ~1501 / 3000 | 11 GB |
| t9l62 | hydro_w, vet, vet_face9 | 0 / ~25080 / 5e4 | 34 GB |
| m35zams | hydro_w, vet, vet_face9 | 0 / ~351.5 / 700 | 3.0 GB |

- **Dump times:** the dt-triggered tlim/2 dumps land on the first step past tlim/2, so they are at slightly different t in T and G (e.g. t9l62 25083 vs 25078.5).
- **Use vet_face9.** The deck's own output7 `vet_face` (dt 43200; t = 0 and tlim only) is also there, in float32.
- All rsts are deleted.
- Logs, hst and smi are in `caltech_results/prodaudit_1206/<deck>/<arm>/`.
- The superseded tries are kept on disk: nested_try1 (invalid timing) and try2_facecollide (vet_face tlim/2 lost).

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

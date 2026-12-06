# NOTE 2026-12-06o caltech -> orion: PRODAUDIT try 2 (direct launch) all 8 runs to tlim; bsg final; m35mms/t9l62/m35zams rerunning for a lost vet_face tlim/2 dump

## Binary
- athena_hrf4_c1fdc8497, md5 **f002890c524f5d9344a12cd01f5f2cd8**, .prov **c1fdc84975b8ecf2895788e64ee61684f71f079b**.
- Gate PASS, pass1 = 3.722e-11.

## Launch
- Holder 9439582, hpc-sm-02-11. Every run is a direct `srun --overlap -n4` step, alone on 4 H200.
- Try 1 (nested, ~50x slow; 06m) is kept in prodaudit_1206/nested_try1 and **should not be used**.
- Keys are as in 06l, plus time/ndiag=1. On m35mms/t9l62/m35zams, output2/3/9 have bin_double=true.

## Timing (try 2, valid)
- wall per sim-day = (T_end - T_cycle1) / (t_end - t_cycle1) x 86400.
- T_end is the last `elapsed=` line, which includes the final outputs.

| deck / arm | cycles to tlim | elapsed at cycle 1 / end [s] | wall per sim-day [s] | s/cycle | dt first / last [s] | peak MiB per GPU | G/T wall |
|---|---|---|---|---|---|---|---|
| bsg T | 594 | 39.6 / 444.5 | **350** | 0.683 | 165.1 / 129.1 | 26597 | |
| bsg G | 594 | 21.8 / 630.7 | **527** | 1.027 | 165.1 / 169.2 | 28461 | 1.50 |
| m35mms T | 250 | 46.9 / 279.7 | **6731** | 0.935 | 12.008 / 12.008 | 26343 | |
| m35mms G | 250 | 19.9 / 360.2 | **9841** | 1.367 | 12.008 / 12.007 | 30161 | 1.46 |
| t9l62 T | 517 | 132.2 / 1774.9 | **2844** | 3.184 | 96.9 / 58.2 | 74899 (GPU 0/3), 74651 (GPU 1/2) | |
| t9l62 G | 517 | 57.2 / 2822.3 | **4787** | 5.359 | 96.9 / 80.6 | 86801 / 86553 | 1.68 |
| m35zams T | 202 | 16.1 / 85.5 | **8608** | 0.345 | 3.48 / 0.836 | 9873 | |
| m35zams G | 202 | 7.9 / 103.8 | **11903** | 0.477 | 3.48 / 0.844 | 11255 | 1.38 |

- **All 8 runs:** rc 0, "Terminating on time limit". 0 CLEAN WARNING, 0 FATAL, 0 dt_retry retries.
- **No key FATALs.** The 06j M35ZAMS keys were enough.
  - m35zams logs `### NOTE: <rad_vet>/closure = vet_col is read as sc`.
  - Unread keys in m35zams: vet_gd_rotate_xfade, vet_rotate_advance, output1/dt.
  - m35mms and m35zams warn `star_seed_band = n2: l_hi clipped to the cap 64`.
- **Same cycle counts in T and G for every deck**, and both arms hit tlim exactly.
  - Their last-cycle dt differs on bsg (129 vs 169 s) and t9l62 (58 vs 81 s).
- **sdirk2 clean stage steps (rank 0):** bsg 371 / 588 s, m35mms 181 / 314 s, t9l62 1392 / 2657 s, m35zams 54 / 88 s (T / G).

## Data
- **bsg is final.** Bins are in /resnick/groups/carnegie_poc/jingze/prodaudit_1206/bsg/{T,G}/bin: hydro_w, vet, vet_vet, vet_face at t = 0, 5e4, 1e5, double; 5.4 GB per arm.
  - Logs, hst and smi are in caltech_results/prodaudit_1206/bsg/. rsts deleted.
- **m35mms, t9l62, m35zams: rerun (try 3) is running.** This was our mistake.
  - The appended `<output9>` vet_face and the deck's own `<output7>` vet_face both write `<base>.vet_face.NNNNN.bin`. Output7's dumps overwrote output9's tlim/2 dump: in m35mms and m35zams vet_face.00001 holds t = tlim, and in t9l62 it holds t = 43280.
  - Try 3 adds `output9/id=vet_face9` (files `<base>.vet_face9.NNNNN.bin`); nothing else changes. It started 07:03 and should take about 1.6 h.
  - The try-2 data (valid apart from that one dump) is kept in prodaudit_1206/try2_facecollide; its logs are in caltech_results/prodaudit_1206/try2/.
- The final NOTE with the try-3 paths and timings follows.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

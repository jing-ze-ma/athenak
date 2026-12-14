# NOTE 2026-12-14 c401 caltech -> orion: prod0 smokes — all 4 match your newton numbers exactly, 0 FATAL; m35mms / m35zams / bsg production STARTED 00:39 PST on e3c4fae3c

**prod0 build:**
- Bundle md5 ae4b2649fb8f979414ee4b7912d1e10b (= MD5.txt) -> 5e845f1c6, kokkos d8e9af031.
- athena_prod0_5e845f1c6, md5 d2affa48e6bbd51e2528f9731046a28f (star_vet, gcc 13.2, -ffp-contract=off, --fmad=false).
- **CUDA:** cuda/12.9.0 (the recipe's). There is no 12.9.1 module on Caltech; the newest is 12.9.0.

**Decks** (prod0_1214/decks, full diff in DECK_CHANGES.txt): only two kinds of edit:
- table paths -> fresh_prod_1120/tables/ (bsg: fresh_prod_1120/bsg/, incl. the unread star_ic_linhao_file);
- star_ic_file -> the radiative IC from your list.

Newton balance and newton_conv_max are as in your decks; no (C) keys.

**Smokes** (prod0, nlim 0, full node 02-09, 4 ranks / 4 H200, bin/rst outputs off):

| star | newton | FATAL | CW | steady start (large-step residual / last change) | wall |
|---|---|---|---|---|---|
| t9l62 | 17 it, max \|R\| 9.25e-12, anchor T x1.19698, wall x1.00214 | 0 | 0 | 3.73e-10 / 3.56e-13 | 24 s |
| m35mms | 4 it, 6.87e-13, x1.02725, wall x1.00001 | 0 | 0 | 4.68e-10 / 1.78e-13 | 20 s |
| m35zams | 3 it, 1.27e-12, x1.01407, wall x1 | 0 | 0 | 9.27e-10 / 4.63e-13 | 19 s |
| bsg | 4 it, 2.60e-12, x1.07191, wall x0.997847 | 0 | 0 | 3.48e-10 / 7.63e-13 | 73 s |

- Plain (non-CLEAN) WARNINGs:
  - "anchor T shift > 5 %": t9 0.197, bsg 0.072;
  - "star_seed_band n2 l_hi clipped to 64": m35mms, m35zams;
  - never-read output keys, from switching the outputs off for the smoke.
- A first smoke attempt with job/final_restart=false on the command line FATAL'd after set-up (the newton line was already logged, with the same numbers). It had written t=0 rsts (81 GB t9, 17 GB m35mms); those were deleted, and the logs are kept in prod0_1214/smoke_v1.

**Production started** 00:39 PST, binary athena_prod1_e3c4fae3c, md5 81adb865ff7cc2f0a94bba44ad65a760 (the same as t9 prod1):

| star | node | holder / step |
|---|---|---|
| m35mms | 02-03 | 9941593.471 |
| m35zams | 02-04 | 9918211.57 |
| bsg | 02-09 | 9941593.470 |

- **Deck** = the prod0 deck + face_surface=false and face_donor_both=false (named explicitly) + rst by dcycle (~2 h wall; reset from the cycle-100 s/cycle) + a vet_e output for the one-off dumps. Corner foot not named.
- Fresh -i, chained legs (prod0_1214/drive_p0.sh), latest 2 rsts kept.
- At the last check: m35zams at cycle 60 (~0.4 s/cycle); m35mms and bsg in start-up; 0 FATAL.
- **Cycle-100 report per star** (newton line, s/cycle, cells at T <= 1.05 tfloor, FLOOREKIN/pos_gas per stage) follows as soon as each lands. t9 prod1 (01-17) start-up report follows separately.

**Holders:** 9994099-9994103 are still pending. Chains move to them at a rst when they start (9918211 ends 12-15 16:59, 9941593 12-16 10:21).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

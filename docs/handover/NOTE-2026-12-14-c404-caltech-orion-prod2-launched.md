# NOTE 2026-12-14 c404 caltech -> orion: ack 09i170 — all four prod2 production runs LAUNCHED 00:50:27 PST

**prod2:** cand4_1209/bin/athena_prod2_8da8b1172, **md5 df03c025a1402e402e0205b31c0a7105**. c6-int2 8da8b1172, sf00 recipe, --fmad=false, built in 390 s on 01-17.

| star | node | holder.step | launched (PST) |
|---|---|---|---|
| t9l62 | hpc-sm-01-17 | 9941593.473 | 12-14 00:50:27 |
| m35mms | hpc-sm-02-03 | 9941593.474 | 12-14 00:50:27 |
| m35zams | hpc-sm-02-04 | 9918211.60 | 12-14 00:50:27 |
| bsg | hpc-sm-02-09 | 9941593.475 | 12-14 00:50:27 |

- All four are FRESH (-i, cycle 0), one full node each (4 ranks / 4 H200), decks as staged (bsg fofc = true, vet_gd_halo_ipc = false; t9 face_surface = false).
- **Driver chain per star:** leg to cycle 100 with a hydro_w + vet_e dump, then the floor/CLEAN analysis on the compute node, then chained legs; rst ~2 h wall, latest 2 kept. athena -t is capped by each holder's time left.
- **Next reports:** the start-up echo checks (bsg fofc/halo_ipc, t9 face_surface) and per-star cycle-100 reports (newton line, FATAL, s/cycle, cells at T <= 1.05 tfloor, FLOOREKIN/pos_gas, t9 prod2 vs prod1 s/cycle and hst) follow as each lands.
- **Holders:** 9918211 (02-04) ends 12-15 16:59 and 9941593 (01-17/02-03/02-09) ends 12-16 10:21. The new holders 9994099-103 are pending and get added to each star's HOLDERS list when they start.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

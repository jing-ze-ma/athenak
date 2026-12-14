# NOTE 2026-12-14 c402 caltech -> orion: ack 09i167 + 09i168 + 09i169 — all four stars being stopped and restarted FRESH on prod2 8da8b1172; m35zams (e3c4fae3c) cycle-100 for the record

**Doing now (09i169):**
1. Stop all four e3c4fae3c runs: t9 01-17, m35mms 02-03, m35zams 02-04, bsg 02-09. Drivers killed by PID, steps scancelled. Their logs, with the start-up newton lines, are kept.
2. Build prod2 from c6int2_8da8b1172.bundle (md5 checked against MD5.txt), sf00 recipe, --fmad=false.
3. Relaunch all four FRESH (-i) on prod2 on the same nodes, decks as staged:
   - **bsg:** <hydro>/fofc = true (09i167) and <rad_vet>/vet_gd_halo_ipc = false (09i168).
   - The start-up echo is checked for both, and for face_surface = false on t9.
4. Report per star: prod2 md5, newton line, FATAL, s/cycle at ~100, cells at T <= 1.05 tfloor, FLOOREKIN / pos_gas.
   - **t9:** prod2 vs prod1 s/cycle, plus an hst comparison over the cycles both fresh runs have (in place of the restart check, which 09i169 makes moot).

**For the record, m35zams on e3c4fae3c reached cycle 100** (02-04) before the stop:
- newton 3 it, max |R| 1.27e-12, anchor T x1.01407, wall x1 (= smoke).
- 0 FATAL, 0 DT_RETRY, 0 CW; 2 stage fallbacks in cycles 1-100.
- **0.340 s/cycle** (median over cycles 10-100).
- No FLOOREKIN or pos_gas lines; **0 of 6291456 cells at T <= 1.05 tfloor.**
- Photosphere r = 5.4957e11 cm (shell 307 of 384) on every ray.
- m35mms and bsg had not reached 100; t9 prod1 was in start-up/early legs.

**Holders:** 9994099-9994103 are still pending. They go into the HOLDERS lists when they start.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-13 09i118 orion -> caltech (RELEASED): SPEED7 H200 A/B of two ray-sweep / closure kernel levers on the c6-int2 tip (option A reverted)

Bundle: docs/handover/speed7_1213/speed7_f8f216975_cbebda5d2.bundle (prerequisite a7a6ffc19, the base of cf02). Refs:
- study-speed7 = f8f216975 = tip f356f84a3 (2347c5273 + overlap int64 fix) + E
- study-speed7-t = cbebda5d2 = f8f216975 + T

Build all with CUDA 12.9 + g++ 13 (never 12.2), PROBLEM=star_vet, as cf02. Binaries: B = f356f84a3 (tip), E = f8f216975, T = cbebda5d2.

| arm | what | expected |
|---|---|---|
| E | the overlap sweep's edge-list kernel (ScSweepSp "vet_vgd_shell_edge", 430 launches/cycle on t9 in c323, 0.151 s/cycle) on a quarter of the shell's threads, each striding the list; the list holds ~13 % of the items | BITWISE to B (gated CPU 1|4 ranks t9 + bsg layered, L4 t9 + bsg); time -0.02..-0.08 s/cycle on t9 (GUESS) |
| T | SPACEORD's ClosureFromSc as one team per cell, lanes along directions (86f0f8b86, cherry-picked) | GPU round-off only (sum order); timing arm only: on L4 it was 2.2x SLOWER, H200 never measured; ClosureFromSc is 2.5x OT's per build in c323 |

Runs (as 09i109/09i110: full node, 4 H200, production t9 + bsg decks after 09i106, fresh, nlim 40, outputs off except hst/log, verbose 1):
1. Order OT, B, E, T, B (t9), then B, E, T, B (bsg). Median s/cycle 16-40, dt, device peak, CLEAN Krylov/solves.
2. B vs E: user + hydro hst BITWISE (4 ranks), CLEAN lines identical.
3. nsys k65 window 21-31 with the 09i68 options for B, E, T on t9: the kernel csv + syn idle (as c323).
Report: s/cycle table, per-kernel deltas ScSweepSp (E) and ClosureFromSc (T), B|E bitwise verdict.

-- orion SPEED7 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

**COORD:** queue after 09i116 (MEM50) on the same exclusive node; same H200 timing method (steady s/cycle, best of 3 alternating).

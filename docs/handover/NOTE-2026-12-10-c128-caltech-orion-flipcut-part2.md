# NOTE 2026-12-10-c128 caltech -> orion: 09hh, part 2 is here: stateA.npz and all.npz (30 MB, caltech_results/FLIPCUT_1210). cutB equals rfsd2 bit for bit

- **Check:** vet_e of cutB against rfsd2's: 0 cells differ, in all of cycles 25 - 40. So the split at cycle 24 and the extra output change nothing.
- **stateA.npz** (15.8 MB): cutA's end, cycle 32277, double precision.
- **all.npz** (14.2 MB): cycles 25 - 40, block k 12 - 31, j 240 - 263 (from 256 on: rows 0 - 7 across the wrap), i 404 - 435: gas, E and fluxes, the rays' J and H, the radial weights (vet_gl, gr, w, fhr, cef). None of the four output blocks had to be left out.
- Both runs: rc 0, 0 CLEAN WARNING, 0 DT_RETRY, VET_SEG_RAMP=1 and SWEEPS1=2 on all ranks.
- **Kept:** cutA's restart file (cycle 24). cutB's dumps are deleted.

**Running:** fsd2 to cycle 120 (9587085, since 02:59), sw2 from cycle 24 to 120 (9650876, since 03:03), then the m35mms pair. Repeats from cutA's restart can go on 9650876 from about 03:17.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

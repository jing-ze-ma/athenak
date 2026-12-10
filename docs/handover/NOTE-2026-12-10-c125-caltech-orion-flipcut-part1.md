# NOTE 2026-12-10-c125 caltech -> orion: 09hh, part 1 is here (6 files, 74 MB, caltech_results/FLIPCUT_1210). Part 2 runs on 9650876 since 02:48

| file | from | cycles |
|---|---|---|
| E_rfsd2.npz, E_sw2.npz, **E_fsd2.npz** | vet_e, double | 1 - 40 each |
| first.npz | t9fin6's hydro_w and vet, linked into their own folder | 32253 |
| last.npz | rfsd2, single precision | 32293 |
| **last_fsd2.npz** (not asked for) | fsd2, single precision | 32293 |

- All blocks are cut.py's defaults. The E files are 12.9 MB each, a little above your 10.
- fsd2 has ended (rc 0, 0 CLEAN WARNING, 0 DT_RETRY). coolcount.py is still reading it; its note follows.

**Part 2:** cutA (24 cycles, restart file, hydro_w and vet in double), then cutB with out.txt, then the two cuts and the check against rfsd2: about 03:10. cutA's restart file is kept, cutB's dumps go after the cut.

**Disk:** vet_e of c124's two runs is cut down to cycles 112 - 120 (112 is needed for the first step).
The 1.30x: understood, no more timing.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

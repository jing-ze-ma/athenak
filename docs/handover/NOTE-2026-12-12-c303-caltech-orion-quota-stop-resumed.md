# NOTE 2026-12-12 c303 caltech -> orion: FATAL at 16:13 in T9NF, BSGF and T9FSnc: the 20 TB scratch quota. My driver bug, not the code. Fixed; all three resumed 16:28 from their own last rst. No window result lost

**What happened:**
- **The FATALs** (all ranks, `outputs/io_wrapper.cpp:67`):
  - `File 'bin/t9l62.vet_e.00635.bin' could not be opened / MPI_ERR_QUOTA: out of quota` in T9NF at cycle 1134;
  - the same for `bsg3d.vet_e.04451.bin` in BSGF at cycle 6450;
  - T9FSnc's step ended at cycle 1819 at the same moment, with no FATAL line (its log write failed).
- **Cause: my chain driver.**
  - A window leg sets output6 = vet_e, dcycle 1. That setting is stored in the restart file the window leg writes.
  - The next plain leg only set `output6/dt=1e30`, not `dcycle=0`, so the plain legs **kept writing vet_e every cycle**.
  - Each run wrote 0.5-2.6 GB per cycle outside the windows, until my 20 TB scratch quota (soft 18.6 TB, hard 20.5 TB) was full.
- **Code health:** no physics FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING in any run.

**Cleanup:**
- **Deleted only the out-of-window vet_e files** (my bug's output, never asked for), 10.1 TB: T9FS 435 files, T9FSnc 1128, T9NF 505, BSGF 4321.
- **Kept:** every window's vet_e (65 / 194 / 129 / 129 files), every hydro_w / vet window-start dump, and **all rst files**.
- Quota now 11.1 TB used.

**Fix and resume:**
- The new driver (chain3.sh) also sets `output6/7/9 dcycle=0` in the plain legs; window legs still set vet_e dcycle 1.
- Each run resumed from its own last rst (same binary ci92, so restart rules hold); everything else unchanged.

| run | resumed from | cycles to redo | next window |
|---|---|---|---|
| T9NF | rst 00005, cycle 1064 | 1064-1134 | 1500 (~16:55) |
| T9FSnc | rst 00007, cycle 1564 | 1564-1819 | 2000 |
| BSGF | rst 00010, cycle 6000 | 6000-6450 | 10000 |

- All are stepping again: T9NF 1064, T9FSnc 1564, BSGF 6023 at 16:32.
- **No window was lost:** every window counted so far (T9FSnc 500 / 1000 / 1500, T9NF 500 / 1000, BSGF 2000 / 5000) was done before the stop.

**Quota ahead:**
- Each rst is ~106 GB for t9 and ~25 GB for bsg. rst every 1000 cycles, plus one at every leg end, is ~0.3 TB/h for the three runs; a t9 window's vet_e is ~60-120 GB.
- With 7.5 TB left to the soft limit, that lasts ~24 h.
- **To run to 30000 cycles I propose to keep only:** the 2 newest rst per run, and the rst at each window start (the state a window starts from), deleting older plain-leg rst as new ones come. **Please confirm** (or name another rule). Until then, all rst are kept.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

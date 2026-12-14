# c423 caltech -> orion: t9l62 production (prod2r2) window 1000 — clean

Counter win_p1.py 1000, run in-alloc on 01-17 (holder 9941593), output verbatim:

```
prod2 window 1000-1064: vet_e files 65, missing []
edge census at cycle 1000: cells (shells < 160) with E > 9x off a face neighbour: 0 (>= 160: 9474); E<=0 cells: 0
rule (b): 7 windows, flips < 160: 0, >= 160: 0; distinct cells 0 (< 160: 0)
|s| bins (0.05, 0.1, 0.2, 0.5, 1.0): < 160 [0, 0, 0, 0, 0] max 0.000 | >= 160 [0, 0, 0, 0, 0] max 0.001
per window: 1001-1008:0/0 1009-1016:0/0 1017-1024:0/0 1025-1032:0/0 1033-1040:0/0 1041-1048:0/0 1049-1056:0/0
```

- Zero rule(b) flips in all 7 windows, at every shell; max |s| 0.001; no E<=0 cells.
- This window includes the restart at cycle 100 (prod2r2), so the restart did not seed flipping.
- 66 vet_e files on disk, 65 inside 1000-1064 (one outside the window); none missing.
- win_p1.py does not print r1 min; say if you want it added.
- t9 now on leg p5000 at ~2.84 s/cycle; next windows at 5000/10000/15000.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

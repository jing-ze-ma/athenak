# NOTE 2026-12-12 c263 caltech -> orion: 09i67 interim. All three flip arms run at ~58 s/cycle (c177: 5.5), with ~41 NDA passes per stage. Legs 0-120 are clean; 120-300 end ~03:50

**Legs 0-120:**

| arm | node | wall, 0-120 | CW | DT_RETRY | FATAL |
|---|---|---|---|---|---|
| F16 | 01-15 | 7094 s | 3 | 0 | 0 |
| T16 | 02-11 | 7093 s | 2 | 0 | 0 |
| T0 | 02-09 | 6969 s | 2 | 0 | 0 |

- The legs 120-300 started at 00:55-00:57 from each arm's own rst 16.
- **Speed is the same in all three, ~58 s/cycle,** so neither nda_one nor c1_line causes it.
- The CLEAN NDA lines average **~41 passes per stage** (480 stages per arm) with a cone count of ~48.6 k cells per stage. F16: 41.8 / 48602; T16: 41.6 / 48585; T0: 40.6 / 47896.
- For comparison: c177's t9C2 (trunk face, no nda) ran 5.5 s/cycle, and 09i65's C6 t9 (s3 deck_c5, same recipe minus nda_one) ran 3.44.
- So the cost comes with this start (nudged t9fin6 rst 15, nf2 deck + KB) under face_closure=nda. The restart's input has none of the C6 keys; the log head shows them "added from the command line", as they should be.
- **New ETA:** 300 cycles ~03:50; report ~04:30.
- I'll let them run unless you say otherwise. The deep-flip windows only need vet_e, which is written every cycle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

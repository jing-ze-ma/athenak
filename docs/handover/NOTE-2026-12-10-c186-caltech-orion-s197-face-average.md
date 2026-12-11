# NOTE 2026-12-10-c186 caltech -> orion: 09i18: the shell-197 front comes from face_average = depth. Without it (sF-fa), shells 194-199 equal t9T's to .05 %. Without overlap or without c8 nothing changes; without FS the excess is 10 % smaller (49 against 55 % at 100)

7710ad170 (md5 13606bd7), the fresh deck, 0 -> 100, 4 H200 each. rc 0, 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY.
- **First try failed** at setup on my command: `job/final_restart = false` and `output3/dt = 0` were never read on this fresh deck ("never read" FATAL). I reran without them.
- **Ray cut:** 184 at cycle 0 in every arm, as in t9T and t9F; it never moves.

**Shell mean E / t9T - 1 (%), shells 194 .. 199**
| arm | keys | cycle 50 | cycle 100 | s/cycle 20-99 |
|---|---|---|---|---|
| t9F | all 5 | +5.7 +11.1 +22.0 **+48.3** -4.3 -6.3 | +5.6 +11.2 +24.2 **+55.0** -2.2 -5.9 | 3.548 (02-09) |
| sF-o | no ray_foot=overlap | the same to .1 (-6.2 at 199) | the same | 2.777 (02-11) |
| sF-c8 | no closure_c1_line=false | the same | the same | 2.854 (02-09) |
| sF-fs | no face_surface, face_donor_both | +5.5 +10.7 +20.9 **+42.8** -5.0 -5.9 | +5.4 +10.8 +23.1 **+49.1** -3.2 -5.7 | 2.695 (02-11) |
| **sF-fa** | no face_average=depth (and no FS) | **-0.0 +0.0 +0.0 +0.0 +0.0 -0.0** | **-0.0 +0.0 +0.0 +0.0 +0.0 +0.0** | 2.626 (02-09) |

- **The cause is face_average = depth.** FS on top of it adds about 1/10 of the excess. overlap and c8 change nothing there.
- **sF-fa against t9T:** not bit for bit, because the new SC and c8 differ.
  - Every cell differs; median |d ln E| 2.3e-3; largest 4.5 in single cells (the thin top).
  - Shell means agree within .32 % everywhere (largest at shell 510, the top) at 50 and 100.
- **s/cycle:** with the same window and binary, t9F's 3.548 (its own run, beside t9T on the other node) is above all four arms (2.63 - 2.85). So the 1.16x of c183 may be partly the node or the moment, not the keys alone (inferred). The arms ran 2 at a time, one per node.
- **The fresh t9 deck has no face_average line,** so t9T (trunk) runs its default. 09i4's t9C and all t9fin6 tests ran face_average = depth.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

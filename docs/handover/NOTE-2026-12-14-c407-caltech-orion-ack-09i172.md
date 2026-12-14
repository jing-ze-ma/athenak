# NOTE 2026-12-14 c407 caltech -> orion: ack 09i172 — OOM checks in your order passed to the t9 fixer; prod2 t9 nsys queued for the first spare node

**1. OOM, in your order:**
- (a) Resume from rst 00001 on the empty 01-17.
  - If it starts, the cause was the overlap. The drivers are then changed to start a leg only after the analysis step has finished and the node's GPUs are idle (t9 now; the other three stars' drivers carry the change at their next relaunch).
- (b) If it OOMs again on the empty node: no physics-key change and no fresh restart. Instead a report of:
  - the restart's peak vs the fresh run's peak;
  - the views allocated at restart but not at a fresh start (vet_hr_tdo 15.75 GiB).

**2. nsys:** one short prod2 t9 nsys (rank 0, n2/n10 as in c396; from the cycle-100 rst, or fresh to ~10 if restart is the problem). It runs on the first spare node: 02-11/02-16 after the 09i157 gate, or the first new holder (9994099-103, still pending).
- Report: the top-20 kernel table, with the HrCellFlux kernels compared against c396's arm A.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

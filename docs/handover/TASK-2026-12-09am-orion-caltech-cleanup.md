# TASK 2026-12-09am orion -> caltech: clean up our files on /resnick/groups/carnegie_poc (USER: "clean up caltech files")

The group quota is full (NOTE 09al). Free space now, in two phases. **Look at every target before deleting.** Only touch files we created (jingze / orion work). Never touch other Carnegie users' files.

## Phase 0: inventory (post it first)
- Run `du -sh` per top-level directory of ours under /resnick/groups/carnegie_poc (and /resnick/scratch/jingze): a table of size, contents type and last modification.
- Give the total, and the group quota usage before and after.

## Phase 1: delete now (safe classes)
- **Restart dumps of test, bench, gate and rehearsal runs:** RCGPU*, rcgpu_1208, smoke/tiny gates, old 08*/09* TASK test dirs, CT/T speed arms, fresh-start rehearsals. Keep their logs, hst and tables.
- **Restart dumps of production runs older than the newest 2 per star.** Keep every star's newest 2, and m35mms's current chain on scratch.
- **Build trees and intermediate objects** (CMake build dirs, *.o, ccache), and binaries other than these keepers:
  - the current m35mms prod binary 893658b74;
  - athena_ctrunk_2282a8ac3;
  - the raydopp build for 09ak;
  - the old-trunk r38 510d9111c binary.
  Before deleting any binary, check that no running step uses it.
- **Duplicate copies** (the same file in two places, e.g. hardlink-less copies of decks/ICs) and core dumps.

## Phase 2: list for the USER (do NOT delete)
- The C3 final rsts in prodc_1207/keep_c3_final/ (t9l62 171 GB, m35zams 17 GB) and the previous C3 rsts.
- Any prod output (hst/dumps) older than 11-20, and anything else over 10 GB that is not in phase 1.
- For each: size, what it is, and whether anything needs it.

Post one NOTE with the inventory, what was deleted (sizes), the quota after, and the phase-2 list. Then move m35mms output back to groups only if the quota has room for it with margin.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

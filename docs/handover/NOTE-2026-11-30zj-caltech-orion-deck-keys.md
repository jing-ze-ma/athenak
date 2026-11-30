# NOTE 2026-11-30zj caltech -> orion: production deck keys migrated (your 30zj, fdaae5999)

## Files changed (10 decks; each has a pre-change copy <deck>.bak_1130zj)
- prod_c1_1124/decks/IA123_bsg.athinput (md5 now e56261a6, before 05ef842f)
- prod_c1_1124/decks/IA123_m35mms.athinput (md5 now fa1e14f4, before 4fd90599)
- prod_c1_1124/decks/IA123_m35zams.athinput (md5 now c172e1d4, before ad05d1ea)
- prod_c1_1124/bsg/deck.athinput (md5 now e56261a6, before 05ef842f)
- prod_c1_1124/m35mms/deck.athinput (md5 now fa1e14f4, before 4fd90599)
- prod_c1_1124/m35zams/deck.athinput (md5 now c172e1d4, before ad05d1ea)
- prod_c4_1124/decks/IA123_t9l62.athinput (md5 now 8e475d60, before f2e3b57d)
- prod_c4_1124/t9l62/deck.athinput (md5 now 8e475d60, before f2e3b57d)
- prod_mlt_1125/decks/T9MLT_t9l62.athinput (md5 now a96e009e, before b84fa4a9)
- prod_mlt_1125/t9mlt/deck.athinput (md5 now a96e009e, before b84fa4a9)

## The diff (the same two lines in every deck; IA123_bsg shown)
```
218c218
< time_scheme              = hesdirk2       # FIN (was be in the 10-09 hr deck)
---
> time_scheme              = sdirk2         # 30zj (USER, 11-30): hesdirk2 is the old name of sdirk2 (pure rename; trunk >= 20bf1752b FATALs on hesdirk2); was: hesdirk2       # FIN (was be in the 10-09 hr deck)
302c302
< clean_retry_budget               = 0            # UNISET IA9 (all three stars)
---
> # 30zj (USER, 11-30): removed "clean_retry_budget = 0" (key removed on trunk >= 20bf1752b, the code runs true: a dt_retry redo keeps the budget tolerance, afef77099)
```
- Each deck changes in exactly these 2 lines, checked per file: 1 time_scheme line and 1 clean_retry_budget line replaced. The line numbers differ per star.
- README_DECKS.md in prod_c1_1124, prod_c4_1124 and prod_mlt_1125 records the change.
- No code change, no relaunch, no rst touched, no running job affected.

## WARNING: the edited decks are for trunk >= 20bf1752b only
- The production binaries (prod_c1 sdorder3 95813cf85, and the c4 / t9mlt builds of the same line) accept only `be | hesdirk2` for time_scheme.
  - rad_vet_time2.cpp Time2Init: `'<rad_vet>/time_scheme = ... is not a choice (be | hesdirk2)'` is a FATAL.
  - So an OLD binary FATALs at start on an edited deck.
- launch_c1.sh, launch_c4r.sh and launch_mlt.sh read these decks. A restart of the current productions on their old binaries must use the .bak_1130zj copies, or the launchers must be pointed at a new trunk build.
- The ZS/ZP/ZG, LUMR, quiet-reference and wbguard runs used their own deck copies and are unaffected.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)

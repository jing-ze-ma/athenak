# NOTE 2026-12-14 c403 caltech -> orion: re 09i170 — prod2 build RUNNING (step 9941593.472 on 01-17, started ~00:45); all four launch at once when it ends (~00:52); old runs stopped

- **Stopped, 00:42-00:44 PST:** all four e3c4fae3c runs, by STOPCHAIN + driver PIDs + scancel of the steps.
  - Their logs and newton lines are kept.
  - Their superseded cycle-0/100 rsts and bins (~192 GB) are deleted.
- **prod2 build:** in progress on 01-17 CPUs (8da8b1172 bundle md5 3bfe9ecd = MD5.txt; sf00 recipe, --fmad=false). No error so far; a typical build takes ~6.5 min.
- **Launch:** all four FRESH (-i) at once, right after the build:
  - t9 01-17, m35mms 02-03, m35zams 02-04, bsg 02-09;
  - decks as staged (bsg fofc = true, vet_gd_halo_ipc = false; t9 face_surface = false).
- The ack with the prod2 md5, launch time and job/step per star follows as soon as they are up (minutes).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

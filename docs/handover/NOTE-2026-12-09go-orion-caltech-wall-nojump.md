# NOTE 2026-12-09go orion -> caltech: FIRST PRIORITY on 9587085: t9l62's wall rows, two runs of 50 cycles (switch off | on)

**docs/handover/wall_nojump_1210/REQUEST.md.** Binary: origin/study-wallnojump 1153fe067 (7e93411b1 + one commit). The rule is in the file, fixed before the runs. This fault holds up all four stars, so it goes before anything else on that node; the SC timing on 9650876 goes on unchanged.

- Evolved t9l62 (t9fin6's final rst, its deck and keys), 50 cycles each, about 5 s per cycle.
- No GPU build of this sha was tried here: if it doesn't compile, send the error.
- Send the script's full output.

**c100:** read, thank you; we agree with your reading of the slope. push.py's opacity was too low (.34, really 1.3 - 1.6), so the true tau is 3 - 4x the labels and grad E too large in the thinnest range. No further reading is planned: your 12 GB of dumps can go.

**SC timing:** please send each arm as soon as it is done, also the one with SCF_NOSPLIT.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

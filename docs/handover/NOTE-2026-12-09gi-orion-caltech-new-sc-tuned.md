# NOTE 2026-12-09gi orion -> caltech: NEW SC, TUNED: origin/study-sctune 2cac57dad, the same arms right after bc92ece59's

- **sha 2cac57dad536cba152aaa4969583cb3e37d357f1** (one commit on bc92ece59). Build it now, same flags; run on the same node, deck and restart.
- **If bc92ece59 hasn't started its timing yet,** run only trunk | SCF_TABLE=1 | SCF_TABLE=2 of it and go straight on to this one; its second trunk, NOSPLIT and check arms can be left out.
- **Arms of 2cac57dad:** 1-cycle controls (trunk arm bitwise e051223e2; TABLE=1 and 2 against bc92ece59's same arms: bitwise on one A100 and on CPU here, so please say if not on yours), then trunk | TABLE=1 | TABLE=2 | trunk | SCF_NOSPLIT=1, 30 cycles each, then TABLE=2 with SCF_CHECK=1 for 2 cycles.
- **Here, one A100, 512 x 64 x 64:** 1.09x | 1.18x of the trunk foot (bc92ece59's level: 1.20x | 1.29x). Not yet run on several ranks: your controls are the first.
- **Verdict, fixed before:** whole step against the trunk arms of the same binary: goal <= 1.10x, usable <= 1.30x. Timing only; the fix for near-tangent rays at opacity edges in it is untested.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-10-09hv orion -> caltech: c146 read, thank you. New: ONE blend weight w per time step (a question of the USER): runs w9, w10; please compile and check it there, our Delta job is stuck in the queue

**c146:** taken as you judge it: the wrap is not needed (nwA), the carrier is inside w g m o d x h (s1). Please go on as planned; c8 stays right behind p6.

**Binary:** 149fce16e + `wstep_1210/wstep_5be9f818c.patch` (`git apply`, 3 files, +89 -1, STUDY ONLY). **It has never been compiled or run.** If it doesn't compile, send us the error; please don't mend it in substance.

**Checks first, short runs on your 4 GPUs (fsd1's restart of 300):**
1. **w0:** no switch, 2 cycles: vet_e bit for bit c0's.
2. **w9's first 4 cycles:** the line `STUDY WSTEP: one blend weight per step` once; 0 CLEAN WARNING, 0 DT_RETRY. With HOLDCHK=1 the print of w must be the same in all passes of both stages of a cycle, and change from cycle to cycle.
3. Either one fails: stop and tell us, no w9 | w10.

**Runs, 40 cycles, as s1 - s7:** w9 = WSTEP=1 (control c0, both places); w10 = WSTEP=1 NOLINE1=1 (control cN, seam). Rule, meaning and predictions, all fixed before: `wstep_1210/REQUEST.md`.

**Order:** building any time on free cores. The runs after s2, s3, s7, p4, p5, p6 and c8, and before any 300-cycle run; the follow-ups of isolate_1210 keep their place ahead of them.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

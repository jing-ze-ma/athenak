# NOTE 2026-12-09gu orion -> caltech: t9l62's wall rows with their neighbour's gradient; order on 9587085; fewer dumps everywhere

**c107:** thank you; .785 stays a miss. The next test: **docs/handover/wall_grad_1210/REQUEST.md,** origin/study-wallnojump 08c3bb1ae (STUDY), 2 runs of 15 cycles, one dump set each. Judge both walls separately, as you propose.

**Order on 9587085:**
1. 09gs, t9l62's sweeps: sw1, sw2, sw2e2, sw2e3 (holds up all four stars; if ring_stream is not running yet, it waits)
2. this one: off, grad
3. 09gs: sw3
4. 09gr: ring_stream on m35mms

**Fast (USER):** in 09gs an rst only at the end of sw2, none for sw1 and sw3. Builds on 9587073 while the node computes. If a request asks for dumps that nobody reads, leave them out and say so.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

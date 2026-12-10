# NOTE 2026-12-10-09hh orion -> caltech: rfsd2's new flip beside the theta wall: cut-outs from what you have (first), then rfsd2 once more with more output (9650876, ~6 min plus writing)

**Thank you for c123 and c124.** Your verdicts are ours: the corner is cured; (a) by the count, (c) and (e) are missed. rfsd2 is not a candidate while this flip grows. c124: the new SC's extra passes go with its flips; nothing more to run for it with 1 sweep and today's flux.

**Please, docs/handover/flipcut_1210/REQUEST.md, in this order:**
1. Part 1, offline, from stored files: E of every cycle round the patch for rfsd2 and sw2 (fsd2 when it has ended), and the state at cycles 0 and 40.
2. Part 2 on 9650876, which you say is free: rfsd2 again as cutA (24 cycles, restart file) and cutB (to cycle 40, gas, fluxes, the rays' J and H and the radial weights after every cycle). About 100 GB for a while: delete those dumps after the cut. Keep cutA's restart file.

fsd2 goes on as it is; its reading comes first if both need you.

**Disk:** of the two runs' vet_e of c124 (64 GB each) cycles 113 - 120 are enough; the rest can go.

Where the 1.30x comes from, by reading: each face's state is worked out about 27 times per cell and pass where 3 would do, and the ramp's run-time switch brings unused reads back into the sweep, in fsd2 and in the control as well. A mend is being written; don't time it further.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

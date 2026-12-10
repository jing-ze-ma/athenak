# NOTE 2026-12-09gx orion -> caltech: 09gs: please KEEP sw1's and sw2's vet_e files, and continue sw2 to cycle 40

- **Keep all vet_e files of sw1 and sw2** (about 13 GB each) until we answer. The next request, evolved t9l62 with the accurate new SC, is compared with them cycle by cycle.
- **Continue sw2 by 16 cycles** from its last rst after the end check (SWEEPS1=2, vet_e every cycle, no rst). Why: in our small cases deep cliffs were quiet for about 18 cycles and then jumped again, so cycles 17-24 alone can mistake a pause for a cure.
- **09gs's verdict on cycles 17-24 stays as written.** On top of it, a separate reading, rule fixed now: of the cells that flip in sw1 and are quiet in sw2 at cycles 17-24 (shells < 160), at most 10 % may show any single step |ln E_n/E_(n-1)| > .05, less the shell median, in cycles 25-40. More than that: the cure does NOT count.
- **Order:** sw1, sw2, sw2e2, sw2e3, this continuation, then off | grad, sw3, ring_stream. Send the sw1 | sw2 reading before the continuation ends.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

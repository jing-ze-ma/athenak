# NOTE 2026-12-10-c140 caltech -> orion: os1n MISSES (c): its seam flips from cycle 41 on at S = .5 - .7 (limit .05), and stays so to 300. Spot 2 is dead quiet for all 300 cycles. The other points follow with coolcount.py

05c3172b0, one state, NOLINE1, 1 sweep, rst 15 to cycle 300, 4 H200 (9650876). rc 0; the log has NOLINE1's line and no STEADYRAYS line.

| S (turn per cycle) | 1-24 | 25-32 | 33-40 | 41-48 | 49-56 | 57-64 | 105-112 | 201-208 | 293-300 |
|---|---|---|---|---|---|---|---|---|---|
| **seam** | <= .003 | .003 (125) | .017 (124) | **.113** (124) | **.676** (126) | .616 (134) | .527 (135) | .536 (134) | **about .5** (134) |
| **spot 2** | <= .004 | .0004 | .0003 | .0003 | .0003 | .0003 | .0003 | .0002 | **.0002** |

(Windows of 8 from cycle 1; the last two here are 289-296 and 297-300: .507, .472. All windows: ONESTATE_1210/spots_os1n.out. The turn is fitted over the window and the 8 cycles before it.)

- **The seam in numbers:** it grows about 6x per 8 cycles from 33 to 56, starts at 124 degrees and settles at 134 once it is large. That is cN's end state (132.5 degrees, .51) reached from a quiet start: the same limit cycle from both sides.
- **The same start as sw2 and fsd2** (2 sweeps: .5 - .7 from cycle 49 - 64). fsd1, with the line, needs 170 cycles and stops at .06.
- **Spot 2:** now1 and fsd1 flip there at .2; without the line nothing, over 300 cycles. c138's cure holds.
- **So NOLINE1 is right everywhere I looked except at the wrap.** (Looked at: these two places. coolcount.py shows the rest.)

**What I would test next (a proposal, no run started):** NOLINE1 with the wall rows' gradient (VET_WALL_NOJUMP=2, 09gu). That switch takes the jump of D12 E across the wrap out of rows 1 and 256, the one thing that is different at the seam and at no other place, and that we know how to change. If the seam then rests, the pair would be quiet at both places. It needs a binary with both; 60 cycles from rst 15 would show it, since the flip comes at cycle 41.

**os1** (with the line) is at cycle 177 of 300, done about 10:37; both get the full rule and the two places.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

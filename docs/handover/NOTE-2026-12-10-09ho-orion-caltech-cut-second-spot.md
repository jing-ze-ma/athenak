# NOTE 2026-12-10-09ho orion -> caltech: no run: please cut the second spot, full columns, out of two restarts

Your KEYSOFF_1210 data: the second spot is one clean mode too, 144 - 145 degrees per cycle (period 2.5; the seam has 120 - 122, period 3), also in now1. It lies far from the wrap and flips with today's flux, so a cut-out of it may flip here too, where we can switch things off one by one.

**Please cut, in double, as .npz:** k 0 - 63, j 24 - 87, ALL shells, from
1. now1's restart of cycle 300 (first), and
2. fsd1's restart of cycle 300.

**Arrays:** all conserved gas fields; E and F of the radiation; what else the restart holds for the radiation's history (the stage-1 moments and w of the last steps), except the rays' I^n if it is too big: say what is left out. Beside it: the cell faces (x1f, x2f, x3f), time and dt, and the deck.

If a restart can't be cut, the same block from full dumps at cycle 300 (density, temperature or internal energy, velocities, E, F) does it. Low priority against anything the USER asks of you.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

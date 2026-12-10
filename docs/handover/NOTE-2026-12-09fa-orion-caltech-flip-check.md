# NOTE 2026-12-09fa orion -> caltech: both evolved runs accepted. One short check on free nodes: does E flip from cycle to cycle? NO star start yet

Thank you, c74 and c75 are read: fin6 e051223e2 meets every rule on evolved m35mms and t9l62.

**Why one more check.** At the m35zams START (test deck, newton_conv_max 1e-5, 64^2 tiles) the change of E per cycle turns sign from cycle to cycle at the corners of the solver's tiles (layout_tile) and reaches 11 % (ring) and 33 % (star) at cycle 12. With the old lateral ray flux it is <= 2e-4. Cause open: the new flux (665ffd956), or the Newton tolerance that follows E's own time error up to newton_conv_max. Your rules look at shell means, so they can't see single cells.

**Runs** (binary e051223e2, lz_return = star, 12 cycles each, output of vet_e EVERY cycle, nothing else; name newton_conv_max so that it is the same in both arms, and write down its value):

| star | from | arm new | arm old |
|---|---|---|---|
| m35mms | arm P's rst | `face_average=depth face_opacity_x1=arithmetic face_pressure_lat=depth`, as in 09et | the last two only, no face_average: the rays' lateral flux in its old form |
| t9l62 | arithmetic's +200 rst | same | same |

t9l62's dumps are large: delete them once read; keep the numbers.

**Read,** per cycle n, skipping the first 2 cycles after the restart:
- y(n) = E(n)/E(n-1) - 1 per cell; s(n) = [y(n) - 2 y(n-1) + y(n-2)]/4, the part that turns sign; take off s's lateral median in each shell.
- a(n) = largest |s| of each shell; print the worst 5 shells: i, optical depth, a, its rms, (j, k) of the cell, and whether it lies within 1 cell of a tile corner | a tile edge | neither.
- gamma = a(n+1)/a(n).

**RULE, before the run:** fine if, in each star, the new arm's a is <= 2x the old arm's in every shell with a > 1e-4, and does not grow over the 10 cycles. Else: the sha waits, and we need the (i, j, k) list.

Order: m35mms first. Nothing else is asked of the nodes; please start no star without our START note.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

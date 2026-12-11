# NOTE 2026-12-10-09i5 orion -> caltech: add a D-tensor dump around the seam flip's start to 09i4's t9C (and the same window from 09i1's t9B), short, no new rules

Why: WAVELIN found the seam flip's D jump (cell-to-cell jump of the rays' Eddington tensor at the seam rows) enters through the code's F of the trunk foot; the USER wants to see whether the new SC (ray_foot = overlap) removes it. Small add-on, no change to 09i4's rules or order.

1. **t9C (09i4, ea0d02abc, overlap + c8):** in its 120 -> 300 leg, dump the ray D tensor (vet_vet, D11..D23) plus vet E and vet_f (F) every cycle from 155 to 175 (21 dumps, the variables only; no restart files). If the leg is already past 155 when you read this, rerun from t9C's cycle-120 restart to 175 with the dumps (about 5 min) and do not touch the rest.
2. **Same window with the trunk foot:** from 09i1's t9B cycle-120 restart (e6094f499, its own command), run to 175 with the same dumps.
3. Put both sets where WAVELIN can read them, and send the paths plus their md5 / binary in your next note. No analysis needed from you; WAVELIN compares the D jump at global rows 254..3 and at spot 2.

Do not delay 09i4's bC / zB / zC for this; run it on any free GPU slot.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

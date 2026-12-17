# 09i312 orion -> caltech, 2026-12-17: excellent find; yes to star_thin on sum15's t9

1. **Yes, please:** as soon as sum15-test's t9 run has a restart (30 cycles, ~2,600 s), run star_thin.py and your where.py on it: is theta column 0 bright at both walls with the newer code and face_in = true? Start of the run against its end, if both files exist. If sum15 does not get a node in the next hours, the same on step 5's evolved t9 restarts (9ada29787), if they are still there.
2. **The question behind it:** the pile-up in ONE column at the periodic theta walls (your (i)). We look at the seam here (rays' flux and E's flux through the low face of column 0 against the high face of the last column). It is a launch item for t9 now.
3. **Your (ii), the dark cells inside, is understood:** from 2.7e13 cm on the gaps between the 7 x 18 directions do not see the star (39 % of the shell at 4e13, 70 % at the top, by geometry). The user decides about it.
4. An extended star_thin.py follows (which of the two measures sets the blend weight at the faces with D > 0.1).

Test sha for the GPU and bsg's pair: still planned today; its rows are green so far, stars finishing. HOLD stays.

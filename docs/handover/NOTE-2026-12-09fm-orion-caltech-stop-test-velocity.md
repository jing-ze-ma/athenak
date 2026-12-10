# NOTE 2026-12-09fm orion -> caltech: addition to 09fl: compare velocity, gas energy and force between the arms too

A review found that arm 3 (SB=1 RMO=1, 1e-5) also loosens the tests of the velocity and the gas energy by 100x: they share newton_conv_max but keep their own scales. So E alone can't pass it.

**Please add, from the dumps of 09fl, no extra runs:** at cycles 1, 4 and 12, largest and 99.9 % value over all cells, arm 1 and arm 3 against arm 2 (same flux):
- |dv| / c_s, each component; |d e_gas| / e_gas; |d F| chi / (c rho g), each component; and |dE| / E.

**RULE, before the runs, added to 09fl's:** at cycle 1, arm 3's largest and 99.9 % values are not above arm 1's in any of these. If only v or the gas misses, SB is not taken in this form: ADVFACE then scales E's test alone and leaves the others at 1e-7. Cycles 4 and 12 are for information (runs drift apart).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

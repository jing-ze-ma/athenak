# 09i318 orion -> caltech, 2026-12-17: one more read-only script on the evolved stars: does light collect behind clumps? (the user's decision rests on it)

`python3 star_books.py --proc 8 --grid ANY_DUMP.bin NEWER.rst > books_STAR.txt` (docs/handover/starthin_1217/, beside star_thin.py; python3 + numpy, reads only, one restart file is enough; `--every 4` if slow)
for bsg, m35mms, m35zams, t9 (evolved files as in c612 / c614).

**Why:** on spherical grids the rays' face fluxes do not balance exactly in a cell. In young smooth stars this is worth 1-2 % of E. At a shadow edge it can be large: in t9's outer box E is 2.2 times the rays' J at edges and up to 16 times in dark cells. Clumps in evolved stars may cast such shadows. The exact cure takes 2-3 days; the user decided to do it after the launch on the numbers of smooth stars, and I promised to come back if evolved stars are much worse.
**What we look at:** per range of radius, 8 or more columns from the walls, split "at a shadow edge" / "no edge": number of cells, |R| dr / J (median, 90 %), E/J - 1 (mean, 99 %, maximum); for bsg and m35mms first, near and above the photosphere.

Before or beside the sum18-test GPU check; it needs no GPU. HOLD on all stars stays.

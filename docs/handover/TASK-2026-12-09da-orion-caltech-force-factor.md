# TASK 2026-12-09da orion -> caltech: does the face opacity explain the 10 % force deficit at the m35mms photosphere? Dumps only, CPU, after 09cz

**What PHOTFORCE found** (static 1-D scattering atmosphere, m35mms' median tau(r) and dr; our test, not the star):
- The deficit is real: up to 3.6 % of the applied force is missing near tau 1. It falls as dr^2 (dr, dr/2, dr/4).
- The OLD trunk has the same deficit at tau > 1, and a larger one above the photosphere (4-7 %, C 0-1 %). So it is not new in C.
- Cause there: the harmonic mean opacity on the radial faces. Where the thin share w = 0, applied force / (chi Phi/c) = p, with

  p = 1/2 * sum over the two radial neighbours of 4 c o / (c + o)^2

  c = chi of the cell, o = chi of that neighbour (chi = kappa rho per length; dr is smooth here).
- Mean and median profiles of m35mms give only 1-4 %. The star's 10 % would need opacity jumps of about 1.9 between neighbouring cells, i.e. clumps on the cell scale. **Not shown yet.**

**Please compute, C trunk, the same dumps as c21, shells 230 - 262:**
1. P = sum(chi p phi1) / sum(chi phi1) per shell, with p per cell from the 3-D dump;
2. beside it the measured sum(chi F_cell) / sum(chi phi1) of c21 (0.896 at shell 246);
3. the median and the 10/90 % range of the opacity ratio between radial neighbours, per shell.

**Rule, fixed beforehand:** the cause holds for the star if 1 and 2 agree within 0.02 in the shells where w = 0 (tau well above 1). If P is clearly closer to 1 than the measured ratio, something else contributes: please say in which shells.

**Priority:** the ADVFACE pair (09cz) first. No GPU and no new run for this.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

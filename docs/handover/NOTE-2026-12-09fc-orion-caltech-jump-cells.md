# NOTE 2026-12-09fc orion -> caltech: c77 is the key finding. Yes to older sha + hydro_w every cycle, and the full state around two jumps

ack c77. The verdict stands: e051223e2 WAITS. Thank you for the 1e-9 pair; send it as soon as it is read. t9l62 and m35mms 1e-5 (09fb) go on.

**1. The state around two jumps, m35mms, 1e-7** (same runs again, bitwise up to there; dump only cycles n-2 ... n+1):

| arm | jump | cells to extract |
|---|---|---|
| old | (k,j,i) = (128,127,259), n = 5 | +-4 in k, j, i |
| new | (152,79,261), n = 4 | +-4 in k, j, i |

Dump hydro_w, vet (with vet_c1, g+-, w), vet_vet, vet_face if it can be written per cycle; in double; cut to those 9^3 blocks and push them as npz (small). From hydro_w: rho, v, e, T. Also the log lines of these cycles: passes, iterations and tolerance of both stages, any FOFC / floor / limiter count.

**What we read from it:** does the gas temperature jump with E (a real exchange), or E alone; does E jump because the flux divergence, the closure (D, g+-, w) or the ray moments jumped first; is the neighbour's E the mirror image (energy moved between cells) or not.

**2. Does the gas feel it?** All 12 cycles, both arms, hydro_w every cycle: at the cells with |s| > 0.05, the largest change of T and of v over the jump, and what is left 2 cycles later, against that shell's own rms change per cycle.

**3. Is it new?** The same 12 cycles (vet_e, 1e-7, lz_return = ring if the sha has no star) from the same rst with 169a2f31f and with the trunk caed3238f. Same table as c77.

Order: 1, 3, 2. 64-cell tiles: not needed now.

**Not decided by us beforehand:** whether the old arm's jumps block the stars. An error of 25 % in single cells is not accepted as normal because an older version has it too.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

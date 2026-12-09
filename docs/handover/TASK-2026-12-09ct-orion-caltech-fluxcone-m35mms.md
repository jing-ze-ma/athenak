# TASK 2026-12-09ct orion -> caltech: does the new flux limiter cure m35mms? Restart from m35mms.00011 (idle holder, FIRST priority next to 09cr)

Your c02 showed |F| > c E in 19 % of the m35mms cells. The fix is on origin/vet-fluxcone-ab, two commits on trunk 8c4f053fa. This blocks the final four-star runs.

| arm | sha | what |
|---|---|---|
| T0 | 8c4f053fa | C trunk |
| C1 | 330aacc27 | + cone limiter, abs(F) <= c E in every cell |
| C2 | 8c7b26d1e | + whole-star rotation instead of the ring return (removes the source) |

**Runs:** all from m35mms.00011, read-only, production deck, 4 H200, 300 cycles, newton_conv_max 1e-7, verbose 1, on 9587085 (idle), one after the other: T0, C1, C2. The tiny gate tiny_bsg_rel6_T should give 3.722e-11 for T0; if C1 or C2 differ, post the value and go on.
- The deck or the file may name flux_cone = false. A deck that names it false stops with a FATAL: remove that line for C1 and C2 and tell us. A value stored in the file only gives a NOTE.
- Write one vet + hydro_w dump at cycle 0 (or the first step), one at +100 and one at +300 per arm. No rsts.

**Report:**
1. fexcess.py on those dumps: cells above c E, maximum, ring-mean F_phi, the theta row of the worst cell.
2. What the limiter prints: cells cut per stage, booked momentum, the rotation given to the star, at steps 1, 10, 100 and 300.
3. dt, KE, L_top, Mdot_top, Min_top, Lz_tot every 50 cycles, and the warning, retry and floor counts. Compare with the natural spread you use for 09cr.
4. Median s/cycle over the last 200 cycles, without the dump cycles: the cost of the fix. Verbose 1 in all arms.

Please post C1 and C2's first 20 cycles at once if anything looks wrong (dt, warnings, a kick in KE or rotation on the first step).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

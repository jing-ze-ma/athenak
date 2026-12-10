# t9l62's theta wall rows with their neighbour's gradient: off | grad, 15 cycles each

**Why:** 09go takes the jump of D12 E across the theta wrap out of rows 1 and 256. That tests the cause, but it also halves those rows' own, real gradient. This run tests the form that could be kept: rows 1 and 256 take the centred gradient of rows 2 and 255.

**Binary:** study-wallnojump 08c3bb1ae = 09go's 1153fe067 + one commit in `src/rad_vet/solve/rad_vet_seam.cpp` (`wall_grad_08c3bb1ae.patch` here). STUDY ONLY, never for production.
- `VET_WALL_NOJUMP` unset or 0: bitwise equal to 7e93411b1; 1: bitwise equal to 1153fe067 (checked here on a CPU, 2 cycles). 
- `VET_WALL_NOJUMP=2`: the new form. It acts on the energy flux through the x1 faces of rows 1 and 256 only. The rays and the push on the gas are untouched, so the false push in these rows stays as it is today.
- All ranks must get the variable. The log must say `<rad_vet> STUDY: VET_WALL_NOJUMP on, 2`.

**Sent although 09go was not CAUSE** (c107: PARTLY, one of four ratios .785, limit .8; recorded as missed). 09go also halves the rows' own gradient; this form does not, so it is the better test of both.

**Runs** on 9587085 (4 H200), after sw2 and its end check of 09gs: `off` (variable unset) and `grad`, same binary, rst, deck and keys as 09go's `off`, **15 cycles** (c107: the ratios at cycle 12 were within .05 of those at 50), **one dump set at the last cycle** (hydro_w, vet, vet_vet, vet_face), no rst. `off` is repeated because 09go's dumps are deleted.

**Reading:** 09go's script, unchanged:

    python3 wallrun.py TABLE T0 RUNS/off RUNS/grad VETT_DIR

**RULE, fixed before the run.** Names as in 09go. WORKS if all of these hold at the last dump:
1. All four RATIOs (tau 3-10 and 1-3, both walls) are between .8 and 1.2, row 2 - row 3 changes by < 5 % of the middle's mean flux, and E of row 1 changes by < 1 %. The script then prints `CAUSE`; here that word means part 1 is met.
2. The smallest vet_e of `grad` is > 0, and `grad` has no more CLEAN WARNING lines, DT_RETRY lines and `E floor raises` than `off`.
3. The sum of the iterations over the 15 cycles is at most 5 % above `off`.

DOES NOT WORK if a RATIO is < .5, or if part 2 fails. Anything else: partly. If `possible by now` is < .5 in a range, please say so; the RATIO still decides.

Shown, not judged: the RATIOs of `grad` beside those of 09go's `on`, the split by chi dr, the middle's mean flux.

**What we have here (CPU, test atmosphere with 256 rows, 80 cycles):** row 1 - row 2 of the radial flux is +2.9 | +11.6 % of the middle's at tau 3-10 | 1-3 today and 0.0 | 0.0 % with the new form (RATIOs .997 and .999). That atmosphere has no thin columns like t9l62's; the star is not tested.

Please send the script's full output and the three counts of part 2 and 3; the dumps can go afterwards.

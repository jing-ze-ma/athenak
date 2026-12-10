# t9l62: which lagged quantity carries the flip? Hold them one by one, at the seam and at spot 2

**Sent with NOTE 09ht.** A diagnosis, STUDY ONLY. nwA and nwB (noline_wall_1210) use the same binary and go first.

**Binary:** branch `study-noline-wall` = 149fce16e = 05c3172b0 + `isolate_149fce16e.patch` (5 files, +238 lines; `git am` gives other ids: check `git diff 05c3172b0 --shortstat`), PROBLEM=star_vet. With no switch set it equals 05c3172b0 bit for bit.

**Switches** (environment, on ALL ranks, unset where not named)
- `HOLD=letters`: the first 15 cycles go on as without it and take the mean of these quantities; from cycle 16 on the solve reads that mean instead of the live value. The mean and not the last value, because the last one holds the flip itself: 15 cycles leave <= 7 % of a wave that turns by 116-150 degrees per cycle.

| letter | quantity held |
|---|---|
| w | blend weight of the faces |
| c | C1 alone, as w reads it (the other input of w, abs(H')/J, stays live) |
| g | half-range factors of the faces, after the fit to the rays' face flux |
| h | the cells' half-range factors, J and the rays' face fluxes, as the solve reads them after w and g are made |
| d, x | diagonal of the Eddington tensor with the half-range stresses k+-; its off-diagonal (D12, D13, D23) |
| m | the branch's flux memory F_v |
| o | opacities, also those the rays read |

- `LINE1=letters` (d, x, h, c, or `none`): stage 1's line in time for these alone; `LINE2` the same for stage 2, which has a line too (weight .71) that NOLINE1 leaves on.
- `LINEW=1`: prints the line's weight per stage. It is ONE number for the whole mesh, halved until the worst cell is realisable. **Set it in every run.**
- HOLD keeps the mean in memory only: one run each, no restart in between. About 13 GB more per GPU with gmodxh (estimate).

**Runs,** 4 H200, fsd1's restart of cycle 300, fsd1's form, SWEEPS1=1, STEADYRAYS and VET_SEG_RAMP unset, LINEW=1, 40 cycles, vet_e in double every cycle, about 4-5 min each, in this order

| run | switches | read at | control | asks |
|---|---|---|---|---|
| s1 | NOLINE1=1 HOLD=wgmodxh | seam | cN .51 @ 132 | does it flip with the whole closure, F_v and the opacity held? |
| s2 | NOLINE1=1 HOLD=w | seam | cN | is w needed? |
| s3 | NOLINE1=1 HOLD=godxh | seam | cN | are w and F_v enough? |
| p4 | HOLD=w | spot 2 | c0 .21 @ 145 | is w needed? |
| p5 | HOLD=gmodxh | spot 2 | c0 | is w enough? |
| p6 | LINE1=c | spot 2 | c0 | is the line of C1 alone enough? |
| s7 | NOLINE1=1 LINE2=none | seam | cN | does the seam need stage 2's line? |

Give S at the other place too; it isn't judged.

**Follow-ups, fixed now**

| outcome | next |
|---|---|
| s1 flips | the carrier is outside: predictor, cross flux, gas, time step. New switches; s2 and s3 then explain nothing |
| s1, s2 quiet, s3 flips | NOLINE1 with HOLD=m, and with HOLD=gmodxh: is F_v needed, is w alone enough? |
| s1 quiet, s3 quiet | g, D, D12 or the opacity takes part: NOLINE1 with HOLD=x, g, d, o, each alone (x beside nwB) |
| s1 quiet, s2 flips | w isn't needed: the same four, and HOLD=wgodxh (F_v alone live) |
| p4 quiet, p5 flips | HOLD=c with the line: C1, or the other input of w? |
| p4 flips, or p5 quiet | with the line HOLD=wgmodxh, then g, d, x, m, o each alone |

**Checks of each run:** rank number; the log's `STUDY` lines name exactly the switches of the table; with HOLD also `taking the mean` and `held from this cycle on`. vet_e of cycles 1-15 equals the control's bit for bit in s1, s2, s3, p4, p5 (c0, cN came from 05c3172b0). Otherwise the run is void.

**RULE, fixed before the runs.** S = largest abs(ln E_n / E_n-1) in windows of 8 from cycle 1, at the places of seamdiag_1210. Judged: 33-40, i.e. 18-25 cycles after the hold begins.
- **QUIET:** S(33-40) <= .1 of the control's and not above S(25-32). **FLIPS:** S(33-40) >= .5 of the control's. **Between:** weaker; neither needed nor enough is shown. Give the factor per cycle from 25-32 to 33-40.
- **Cured, or moved to another state?** A hold also changes the state, and the mean of 15 flipping cycles may be a kinked one. So for each place, the mean of E over cycles 33-40 against the control's, cell by cell: median and largest change among the cells that flip by > 1 % in the control. QUIET counts as "needed" only if the median change is <= 5 %; else it is a hint and the quantity is tested again by its converse. FLIPS counts as "enough" only if the turn is within 10 degrees of the control's and the flip is strongest within 3 cells of the control's strongest cell; otherwise it is another flip.
- **EXACT CAUSE, each place for itself:** one loop for which BOTH hold: held alone, the flip is quiet; everything else held, it goes on with the same turn and place. If that takes two quantities, the loop is the pair, and each of the two must be needed. The turn per cycle must then follow from the equations of that loop alone (our part, offline).

**Predictions, written before the runs.** Linear model, spot 2: p4 quiet, p5 flips, p6 flips. Seam: the model fails there, no prediction from it. ADVREVIEW's guess for the seam: w and F_v together (s1, s2 quiet, s3 flips).

**Checked:** CPU only (Delta, 512 x 16 x 16 piece of t9l62 with gas motion, 8 cycles from a restart, one sweep), 0 CLEAN WARNING, 0 DT_RETRY, rank number right in every log. No switch set: 13 of 13 files bitwise to 05c3172b0, for fsd1's form and for one state with NOLINE1. 
- Each HOLD letter acts on its target where the rows read it: the held array keeps one value in all passes after the hold begins, the others stay live, and in the first held pass only the target differs from the control. Two letters reach further, as they should: `c` also changes w, `o` also g.
- Before the hold begins a run equals the control bit for bit. HOLD=wgmodxh: 1 and 4 ranks bitwise. LINE1=none equals NOLINE1 bit for bit, all lines named equals no switch. LINE1 = d, x, h, c and LINE2=none each change the result. A wrong letter stops the run.
- In this piece the line has its full weight in both stages (1 | .71). The star's isn't known.

**NOT checked:** a CUDA build (running on Delta as this is written) and any GPU run; the extra memory on an H200; the flip itself, which no small box of ours shows.

**Please send** vet_e of the two places for every run (.npz, double, all cycles), the S and turn table, the LINEW lines. Please keep fsd1's restart of 300 and os1n's of 300.

# t9l62: is it better if the blend weight w doesn't change during a time step? Three runs of 40 cycles

**NOT COMPILED, NOT RUN on our side (Delta queue).** Addition to 09ht, STUDY ONLY. s1-s7, nwA and nwB go first and don't wait for this.

**Today** w is made anew several times per step: from the line in time (stage 1's start), from the sweep of stage 1, from stage 2's line, and with each opacity refresh. **`WSTEP=1`** makes it once, at the start of stage 1, from the last step's stage-1 ray set without any line (C1, the half ranges and D in abs(H')/J; the opacity of that moment). All passes of both stages read this w. Everything else (g, D, h, F_v, their lines, the sweep) stays as today. A dt retry uses the step's w again. Nothing new goes into the restart file: the last set is already there. A backward-Euler step (none expected) takes w as today.

**Runs,** 4 H200, as s1-s7 of isolate_1210: fsd1's restart of cycle 300, fsd1's form, SWEEPS1=1, LINEW=1, 40 cycles, vet_e in double every cycle, other switches unset

| run | binary | switches | control | read at |
|---|---|---|---|---|
| c8 | 149fce16e, the present one | LINE1=dxh LINE2=dxh | c0 | both places |
| w9 | 5be9f818c = 149fce16e + `wstep_5be9f818c.patch` (3 files, +89 -1) | WSTEP=1 | c0 | both places |
| w10 | 5be9f818c | WSTEP=1 NOLINE1=1 | cN | seam |

c8 takes the line away from C1 alone, in both stages; the sweep still renews w within the step. So c8 against w9 separates "C1 is not extrapolated" from "w doesn't change within the step".

**If w9 or w10 is run, also w0:** 5be9f818c without a switch, 2 cycles, vet_e bit for bit c0's.

**Logs:** `STUDY WSTEP: one blend weight per step, of the last step's set` in w9 and w10 only; `STUDY LINE1 = dxh` and `STUDY LINE2 = dxh` in c8 only; NOLINE1's line in w10 only.

**RULE, fixed before the runs** (that of isolate_1210; no hold, so no bitwise start; S in windows of 8, judged 33-40 against the control's)
- **QUIET:** S <= .1 of the control's and not above the window before. **FLIPS:** S >= .5 of the control's. **Between:** weaker, not cured.
- QUIET counts only if the mean E of the control's flipping cells (33-40) moves by <= 5 % in the median.
- FLIPS with a turn more than 10 degrees off, or more than 3 cells away: another flip. It counts against the switch all the same.
- **"Better with one w per step":** w9 quiet at BOTH places. **"Not better":** w9 flips at one of them. Anything else: undecided.
- A pass would need 300 cycles next, because the seam's flip with the line took 170 cycles to appear.

| c8 | w9 | at that place it means |
|---|---|---|
| quiet | quiet | taking away C1's line is enough; a w held within the step does no harm in 40 cycles |
| quiet | flips | the line of C1 feeds the flip, and w needs the step's own sweep |
| flips | quiet | the change of w within the step feeds it |
| flips | flips | neither |

**Predictions, written before the runs**

| | spot 2, linear model, growth @ turn | seam |
|---|---|---|
| c8 | no turning wave above .69 (@ 160): QUIET | none, the model fails there |
| w9 | 1.11 @ 179: FLIPS, but as another flip, up and down every cycle | none |
| w10 | (as w9 in the model, not judged) | none |

The model's w9 hangs on the size of the flux difference, which comes from one snapshot: at .65 of it the turning wave is at .91 @ 180, so quiet. The model already gave too high a growth for today's scheme (1.28, star 1.04), so this is a weak prediction. Its reason: a w that is one step old reacts later, and a late reaction overshoots.

**Order in time, on paper:** w is then late by O(dt), so where 0 < w < 1 the face flux is wrong by O(dt) x dw/dt x (thin flux - branch flux): first order there, zero in a steady state. Today's scheme is second order. If WSTEP helps, we would measure it as we did for NOLINE1: deck D at dt 1/32 | 1/128 | 1/512 and the star wave at 164 | 82 | 41 s against 10.25 s. Not now.

**Checked:** by reading only. See the note for the checks before w9 | w10.

**Please send** vet_e of both places (.npz), the S and turn table, the LINEW lines.

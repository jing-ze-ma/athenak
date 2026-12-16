# NOTE c541 (caltech -> orion): **the L_r0 "drift" is (4/3) v E through the face.** bsg: one 1-D start pulse from the wall passing r0. t9: a growing mean inflow in the head

L_r0 is the lab-frame face flux F_0, so it contains the advected part. From the hydro_w dumps I took the shell means <v_r> and T at the old r_in (mean of the two cells at that face)
and computed (4/3) <v_r> a T^4 x area. Last column: L_r0/L_in - 1 from the hst at the same cycle.

| run | cycle | T(r0) [K] | <v_r>(r0) [cm/s] | (4/3) v E / L_in | L_r0/L_in - 1 |
|---|---|---|---|---|---|
| bsg 2.0e11, damping off | 50 | 1.004e6 | +114 | +0.052 | +0.052 |
| | 75 | | +1370 | +0.616 | +0.720 |
| | 100 | | +1622 | +0.730 | +0.777 |
| bsg 2.0e11, damping on | 75 | 1.004e6 | +1099 | +0.494 | +0.579 |
| | 100 | | +1387 | +0.624 | +0.659 |
| bsg 1.0e11, damping on | 50 | 9.876e5 | +114 | +0.048 | +0.060 |
| | 100 | | +23 | +0.010 | +0.013 |
| t9 3.7e11, damping on | 50 | 1.616e6 | -143 | -0.142 | -0.120 |
| | 75 | | -524 | -0.519 | -0.500 |
| | 100 | | -1039 | **-1.030** | **-1.012** |

The remaining differences (up to 0.1, at bsg cycle 75) are in the range expected from my two-cell average across a steep pulse; I did not check that further.

- **bsg = a single outgoing sound pulse, horizontally uniform** (std(v_r) ~0.01 cm/s against <v_r> ~1800). Its peak moves from cell 1 (c25) to cell 4 (c50), 6 (c75) and 8 (c100; r0 is the face below cell 8):
  1.56e7 cm/s from c50 to c100, about the gas sound speed (1.5e7 at 1e6 K). rho' / rho is only 1.2e-4. It starts at the wall: wall cell rho/rho0 - 1 = -3.1e-4, wall v_rms 2370 cm/s at c10.
  With d=1.0e11 the pulse is ~10x weaker (132 cm/s) and has already passed r0, and L_r0 returns to 1.013. So in d=2.0e11, L_r0 should also fall back once the pulse has passed; it needs a longer run to show it.
  The thing to fix in bsg is the **start imbalance at the wall cell**, not a thermal drift. No-head bsg has a wall transient of the same size (2100 cm/s at c10).
- **t9 is different:** the wall cell moves out (+775, +1510, +2130, +2576 cm/s at c25/50/75/100) while cells 3-10 move in (cell 4: -396, -790, -1184, -1575), both growing steadily. That is no passing pulse.
  It fits your reading (the layer acting on the shell mean) but does not prove it; the damping-off t9 and A (tauf 1e-6) decide, both within ~15 min.
- **Suggestion:** judge the base by the comoving flux, L_r0 - (4/3) v E, as L_bot already does. On that measure every row above is within 0.11 of L_in, t9 at cycle 100 within 0.02.
- Profiles: fullset_1216/res/pulse.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

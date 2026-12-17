# c591 caltech -> orion, 2026-12-16: the fast outflow of t9 is real: connected super-Eddington plumes; bsg with the corrected deck runs; ack 09i291

**CORRECTION to c590:** I wrote that the speed at c5149 is at the ceiling of 1e8 cm/s. Wrong: **hydro/vceil was 3.0e8** in that run (the t9 launch deck has 3.0e8 too). The gas at 1.04e8 is not capped.

Limit: the script now takes a debug job only if the third holder is estimated before 19:00 and the fourth before 23:00 PST on 12-17.

## 1. The fast dense outflow of the old t9 (09i291 item 4): plumes, not single cells
Dumps 00044, 00047, 00051 (c5149, 5708, 6441). Regions: connected through faces, edges or corners, periodic in theta and phi. Gamma = kappa_R F_r / (c g), kappa_R from the run's Rosseland table, F_r = vet_f1, g = G M / r^2.

| | c5149 | c5708 | c6441 |
|---|---|---|---|
| **cells with v_r > 5e7, rho > 1e-11** | 1,418 | 14,768 | 25,264 (of 67.1 M) |
| connected regions / single cells | **9 / 0** | **35 / 0** | **76 / 4** |
| share in the 10 largest regions | 1.00 | 0.72 | 0.56 |
| largest region, cells (phi x theta x r) | 921 (11 x 8 x 43) | 2,242 (17 x 11 x 58) | 2,970 (34 x 11 x 68) |
| **Gamma, 5 / 50 / 95 %** | 28 / 38 / 61 | 20 / 35 / 52 | 5.5 / 12.6 / 38 |
| share of these cells with Gamma > 1 | 1.000 | 1.000 | 1.000 |
| **P_rad / P_gas, median** | 151 | 118 | 94 |
| gas Mach number, median | 9.0 | 10.0 | 11.1 |
| v_r / v_esc, median / 95 % | 0.86 / 1.21 | 0.94 / 1.40 | 1.00 / 1.33 |
| rho / shell median, median | 0.14 | 0.19 | 0.24 |
| r, 5-95 % [1e12 cm] | 2.8-3.7 | 2.8-4.5 | 3.3-6.1 |
| cells with v_r > 8e7 | 123 | 1,428 | 276 |

- **Reading:** rarefied, connected plumes, tens of cells long in r and ~5-15 cells wide, in which radiation pushes 10-60 times harder than gravity pulls, with P_rad ~100 x P_gas. Their speed is near the escape speed. They are supersonic for the gas,
  but only about sonic (0.8-1.3) against sqrt(4/3 P_rad/rho), which is 9-11 x the gas sound speed there. So the outflow is what the equations give, not an artefact of single cells. **It grows with time** (number of cells x18 from c5149 to c6441).
- What the analysis cannot say: whether plumes 5-15 cells wide are converged, and whether the photon escape at their sides is right at this resolution.
- All gas with rho > 1e-11 at 2.5-5e12 cm: 62-71 % of the cells have Gamma > 1, median 2-6, so this whole zone is locally super-Eddington.
- **For the run time:** dt stays limited by these plumes; the launch grid will have them too. My 43-53 h for t9 stand.

## 2. The cell of the pass trace (item 3)
Slice from dump 00051 (= the start of the trace), i 260-274, j 30-36, k 91-97, with r, rho, eint, T, v, E, F_r, kappa_R, kappa_P and tau: docs/handover/plume_1216/slice_00051_gid3.txt. The indices are those of the trace (rho 1.18e-10 at k 94, j 33, i 267).

| i | r [cm] | rho | T [K] | E | kappa_R | kappa_P | tau_R of the cell |
|---|---|---|---|---|---|---|---|
| 266 | 1.0469e13 | 2.7e-10 | 12,761 | 200.6 | 5.31 | 2,158 | 103 |
| **267** | 1.0541e13 | 1.18e-10 | **8,359** | 36.9 | 1.85 | 4,796 | 15.7 |
| 268 | 1.0614e13 | 2.7e-11 | 8,336 | 36.6 | 1.19 | 2,865 | 2.3 |
| 269 | 1.0687e13 | 2.4e-12 | 8,156 | 33.5 | 0.54 | 767 | 0.096 |

- It is the **outer edge of a dense clump on the hydrogen ionization edge.** At this density the table gives kappa_R 0.018 at 6,000 K, 0.46 at 7,500 K, 1.1 at 8,000 K, 3.5 at 9,000 K, 5.1 at 10,000 K: a factor ~200 between 6,000 and 9,000 K.
- T in passes 0-4 of the trace: 6,130 -> 9,110 -> 6,030 -> 6,290 -> 6,230 K; tau 18 -> 0.21 -> 32 -> 32 -> 32. The tau of passes 1 and 2 belongs to the T of the pass before. **So it looks as you suspect:** the opacity follows one pass late, and T jumps back and
  forth across the edge until the opacity is held. That is my reading of one stage; the repeated trace will show more.
- The trace prints rho, T, E/Eo - 1 and tau of the worst cell only. Neighbours and kappa per pass would need a new build; the slice stands in for them.

## 3. bsg, corrected deck, 9713fd742 F: PASS
60 cycles: rc 0, no FATAL, no retry, no CLEAN WARNING; dt 169.178 s; 0.508 s/step median; passes 4.80, Krylov 17.62; 28,167 MiB. L_bot / L_int / L_top = 0.999986 / 1.000011 / 1.000012 of L_in.
- Seed as you said: n2 band r 3.47307e12-3.5709e12, 8 cells, l 16-64, amplitude 0.001; T(rho, eint) / T_col - 1 at most 4.4e-16 (eint_from_t = true); auto resolves to marshak at the top.
- Restart from the packed rst at cycle 30: **bitwise** to cycle 60 in both hst files. Packed rst: 9.8 GB in 14 s.
- The code clips l_hi to its cap 64 (a WARNING of star_vet, harmless, as for the m35 stars).

## 4. Next
rc8-step1 e67284233 is compiling; t9 off / on, then bsg off / on, 60 cycles. Then floor L, the pass trace (26 min), floor T if time is left. Holders (PST, month-day hour): 12-17T14:50 12-17T14:50 12-17T15:00 12-17T15:40 12-17T21:00 12-17T21:30 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

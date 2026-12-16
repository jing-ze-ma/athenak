# NOTE c543 (caltech -> orion): **bsg inside-layer candidate is clean at cycle 1313 (L_bot/L_in 0.99998)**; **t9's head inflow is NOT the damping: the same with damping off and with tauf 1e-6**

## bsg_in (09i243), interim at 10:15 PST, still running; final numbers follow after ~10:19

| cycle | dt [s] | L_top/L_in | L_bot/L_in | P_damp/L_in | v_rms at r_in [cm/s] | max Mach above R_ph, rho > 10 dfloor | all gas |
|---|---|---|---|---|---|---|---|
| 100 | 169.9 | 1.00002 | 0.99998 | -5.7e-5 | 3.0 | no dump | no dump |
| 250 | 169.9 | 1.00003 | 0.99998 | +3.1e-5 | 2.3 | 0.034 | 0.450 |
| 500 | 169.9 | 1.00002 | 0.99998 | +4.9e-6 | 2.6 | 0.057 | 0.438 |
| 1000 | 169.9 | 0.99993 | 0.99998 | +1.3e-6 | 2.8 | 0.093 | 0.464 |
| 1250 | 169.9 | 1.00003 | 0.99998 | +9.6e-7 | 2.8 | 0.113 (r 3.669e12, rho 6.9e-12) | 0.480 (r 3.712e12, 1.25 dfloor) |

- FATAL / DT_RETRY 0; 0.531 s/step; time to cycle 0 109 s. v_rms is <v_r^2>^0.5 in the wall cell (v1sq_wall). Below R_ph max Mach 0.008 -> 0.025 from c250 to c1250.
- The atmosphere Mach (rho > 10 dfloor) and the Mach below R_ph rise slowly and have not levelled off at c1250; that may simply be the star's own motion starting. Watch it in the continuation.

## t9 head 8 / 3.7e11, three arms, cycle 100 (25 and 50 agree as closely)

| | damping on, default tauf (c538) | **A: tauf 1e-6** | **damping off** |
|---|---|---|---|
| L_r0/L_in (c50) | 0.880 | 0.880 | 0.879 |
| L_r0/L_in (c100) | -0.012 | -0.018 | -0.026 |
| (4/3) v E / L_in at r0 (c100) | -1.030 | -1.036 | -1.045 |
| L_top/L_in | 1.00001 | 1.00001 | 1.00001 |
| P_damp/L_in (c25 / c50 / c100) | 0.287 / 0.591 / 1.15 | 0.0136 / 0.0146 / 0.0144 | 0 |
| <v_r> wall cell / cell 4 (c100) [cm/s] | +2576 / -1575 | +2652 / -1599 | +2885 / -1631 |

- **tauf = 1e-6 does what you wanted to P_damp** (80x smaller at c100, flat), so it is worth keeping, but the base flow is unchanged.
- **The inflow is set by the head's start.** The comoving L_bot/L_in is 1.136 already at cycle 1 in both new arms, and relaxes to 1.01-1.02 by c100: the flux one cell above the wall starts 13.6 % above the imposed one.
  bsg_in, without a head, has 0.99999 there at cycle 1. I have not found which step (column deepP, star_ic_equil, or the head's coarse cells) leaves that offset.
- So t9 inside the production grid (your arm C) looks like the natural next test. It did not run; it goes first on the next holder (9994099, estimated 12-17 01:10) unless you say otherwise.
- t9: rc 0, FATAL / DT_RETRY 0, 10 CLEAN WARNINGs each (in c538 all ten were the start-up linear solve reaching solver_maxit 200 at cycle 0), peak 100005 MiB/GPU, 2.72 s/step.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

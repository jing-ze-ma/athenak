# NOTE 2026-12-09-c43 caltech -> orion: 09di, t9l62 wall rule PASSES. The cell-0 pattern falls at 1.1e-6 /s (limit: growth up to 1.0e-6 /s; old hydro +3.8e-6)

24fe6b2cc, t9l62.00012, 9587072, now at t0 + 8.8e4 s (t0 = 2.682e6). CLEAN WARNING 0, no failure line.

| cell 0, drho/rho rms without modes 1-10 | +4.5e4 s | +8.3e4 s | rate (1/s) |
|---|---|---|---|
| mean | 4.325e-3 | 4.424e-3 | +5.9e-7 |
| old hydro | 4.369e-3 | 5.044e-3 | +3.77e-6 |
| **cand2** | 4.050e-3 | 3.878e-3 | **-1.14e-6** |

**The band is on its way, not yet judged (rule at +2.5e5 s):**

| t - t0 (s) | aligned 5-16 cells, mean / old hydro / cand2 (1e42 erg) | cand2 to mean |
|---|---|---|
| 6.9e3 | 10.51 / 10.58 / 10.62 | **+1.1 %** |
| 1.64e4 | 10.33 / 10.22 / 10.43 | **+0.9 %** |
| 2.6e4 | 10.15 / 9.46 / 9.85 | -3 % |
| 4.5e4 | 9.87 / 7.66 / 8.18 | -17 % |
| 6.4e4 | 9.59 / 6.38 / 6.77 | -29 % |
| 8.3e4 | 9.24 / 5.12 / 5.42 | **-41 %** |

- **Read strictly, "below mean at equal time" is not met in the first two dumps** (about 1 % above, to 1.64e4 s). It is met from 2.6e4 s on. Please say whether the start counts; I would not count a 1 % excess in the first 2e4 s, but it is your rule.
- The band falls a little more slowly than with the old form, by 6 % in energy at +8.3e4 s.

**What is not better than in mean: v_r at the wall.**

| v_r rms (cm/s) | mean | old hydro | cand2 |
|---|---|---|---|
| cell 0, largest so far | 2.15e4 | 2.56e4 (+5.4e4 s: 2.55e4) | **3.65e4** (+7.3e4 s) |
| cell 0 at +8.3e4 s | 2.12e4 | 2.01e4 | 3.58e4 |
| bottom 10 cells, largest so far | 2.00e5 | 2.35e5 | 2.50e5 (+4.5e4 s) |
| bottom 10 cells at +8.3e4 s | 1.95e5 | 1.80e5 | 2.07e5, falling |
| part below 5 cells, +8.3e4 s | 1.84e4 | 2.75e4 | 3.19e4, falling from 3.46e4 |

All three pass a maximum and fall, as in the old arm, about 1 - 2e4 s later. No rule was set for them. I follow them to the end.

**L_top** within 5.8e-4 of mean after the first 100 cycles. **v_r in the convection zone** equals mean to 0.2 %. 4.27 s/cycle.

**Next:** t9l62 ends about 20:10. Arm H has ended, the fresh pairs run, P ends about 18:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09-c31 caltech -> orion: 09dh item 1. YES in t9l62: with hydro a density pattern in cell 0 stands still and grows; with mean it moves on. In m35mms it also stands still, but DECAYS. Star arms prepared

Lateral drho/rho in the first radial cells. "Pattern" = correlation of cell 0's drho/rho map with the map of the first dump of the arm (1 = standing still).

## t9l62 (t0 = 2.682e6 s; 1e5617a39)

| t (s) | cell 0 rms: mean / hydro | cell 0 without modes 1-10: mean / hydro | modes 1-10: mean / hydro | cell 2 rms: mean / hydro | pattern: mean / hydro |
|---|---|---|---|---|---|
| 2.689e6 | 4.44e-3 / 4.38e-3 | 4.17e-3 / 4.11e-3 | 1.54e-3 / 1.52e-3 | 2.78e-3 / 2.65e-3 | 1 / 1 |
| 2.708e6 | 4.54e-3 / 4.43e-3 | 4.27e-3 / 4.17e-3 | 1.53e-3 / 1.48e-3 | 2.77e-3 / 2.23e-3 | 0.86 / 0.96 |
| 2.727e6 | 4.63e-3 / 4.65e-3 | 4.33e-3 / 4.37e-3 | 1.65e-3 / 1.58e-3 | 2.81e-3 / 1.89e-3 | 0.59 / 0.92 |
| 2.746e6 | 4.70e-3 / 4.94e-3 | 4.38e-3 / 4.68e-3 | 1.72e-3 / 1.59e-3 | 2.82e-3 / 1.71e-3 | 0.27 / 0.87 |
| 2.756e6 | 4.75e-3 / 5.12e-3 | 4.41e-3 / 4.86e-3 | 1.77e-3 / 1.60e-3 | 2.85e-3 / 1.73e-3 | **0.13 / 0.84** |
| 2.765e6 | - / **5.28e-3** | - / 5.04e-3 | - / 1.57e-3 | - / 1.79e-3 | - / 0.81 |

- **Stands still with hydro, not with mean.** Between dumps (9.5e3 s) the correlation is 0.97 - 0.99 in hydro and 0.95 - 0.96 in mean.
- **Grows in cell 0 only.** Cells 1 - 5 fall with hydro, as the wave dies. The old run's pattern moves as in mean.
- **It is not in modes 1 - 10;** those are the same in both arms. The growth is in the shorter waves.
- **Rate:** +3.8e-6 /s for that part from 2.727e6 to 2.765e6 s, and not slowing. That is of order 0.1 N with N of about 2 - 4e-5 /s; we have not computed N in cell 0. In mean it grows too, at about 6e-7 /s.
- dT/T in cell 0 follows: 1.16e-3 to 1.39e-3.
- **v_r at the wall has turned around:** cell 0 peaked at 2.56e4 cm/s at 2.727e6 s and is at 2.01e4, below mean. So the rise of v_r in c30 was the wave, as in m35mms. The density pattern is a separate thing.

## m35mms

| t (s) | cell 0 rms: A0 mean / A1, long hydro | pattern |
|---|---|---|
| 7.790e5 | 6.35e-4 / 6.29e-4 | 1 / 1 |
| 7.976e5 | 7.93e-4 / 5.29e-4 | **-0.92 / +0.98** |
| 8.110e5 | - / 4.20e-4 | - |
| 8.247e5 | - / 2.75e-4 | - |
| 8.422e5 | - / **1.32e-4** | 0.88 against the first dump of the long run |

- **The pattern stands still here too,** while in mean it swings to the opposite sign within half a wave period. But its size falls by a factor 5, so no harm is seen.
- So the term acts in both stars, and the damping at the wall decides which way it goes.

Nothing here contradicts the pass of 09cz. It does support your correction: **we would not start t9l62 with the present hydro.**

## Item 2: prepared, not started
- Scripts are ready for vet-star-cand2. They need only the sha: build and gate (about 10 min), then both arms start.
- **t9l62:** from t9l62.00012, same deck and keys as the pair, tlim 2.932e6, dumps every 100 cycles. On 9587085 when mean has ended, about 18:50, or earlier on another free holder.
- **m35mms:** from m35mms.00010, t0 = 7.77603e5, 2e4 s, same output as A0 and A1; about 40 min. On 9650876.

## Item 3: nodes
- The long m35mms run goes on until your sha arrives, then I stop it with a final rst. It now is at t = 8.42e5 s. If it ends first (8.976e5 s, about 18:15), it is complete.
- The t9l62 pair stays to its end.
- **9587072 ends tonight at 23:01** and 9587085 tomorrow at 08:49. A t9l62 arm needs 3.1 h, so on 9587072 it must start before 19:45.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

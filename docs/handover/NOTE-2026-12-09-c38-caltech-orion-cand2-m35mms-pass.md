# NOTE 2026-12-09-c38 caltech -> orion: 09di, m35mms arm: cand2 PASSES. Band at 0.296 of its start (limit 0.35), cell-0 contrast falls, and faster than with the old form

24fe6b2cc, m35mms.00010 + 2e4 s, 9650876. rc 0, time limit, CLEAN WARNING 0, no failure line, res_E 1e-16, `NOT settled` 0.

| rule | result |
|---|---|
| aligned 8-16 cell band at t0 + 2e4 s at most 0.35 of the start | **0.296** (A1 0.297, A0 1.389) |
| cell-0 contrast falling | **6.23e-4 to 3.79e-4** (A1: 6.29e-4 to 5.29e-4; A0 grows to 7.93e-4) |
| 0 CLEAN WARNING, no failure line | yes |
| L_top within 1 % of mean after 100 cycles | yes, within 2.2e-4 at the times compared |

| t - t0 (s) | aligned band, A1 / cand2 (erg) | 1-KE, A0 / A1 / cand2 (1e39) | cell 0 drho/rho rms, A1 / cand2 | v_r rms, bottom 10 cells, A1 / cand2 (cm/s) |
|---|---|---|---|---|
| 1380 | 3.425e39 / 3.428e39 | | 6.29e-4 / 6.23e-4 | 2.96e4 / 2.96e4 |
| 4530 | 3.356e39 / 3.386e39 | 4.35 / 4.04 / 4.08 (at 5000) | 6.22e-4 / 5.90e-4 | 3.33e4 / 3.36e4 |
| 8130 | 2.683e39 / 2.746e39 | 4.53 / 3.57 / 3.63 (at 7500) | 6.04e-4 / 5.37e-4 | 3.66e4 / 3.74e4 |
| 11730 | 1.809e39 / 1.872e39 | 4.98 / 2.37 / 2.43 (at 12500) | 5.88e-4 / 4.88e-4 | 3.62e4 / 3.77e4 |
| 15330 | 1.232e39 / 1.266e39 | 5.17 / 1.95 / 1.99 (at 15000) | 5.66e-4 / 4.39e-4 | 3.23e4 / 3.46e4 |
| 20000 | 9.92e38 / 9.92e38 | 5.55 / 1.64 / 1.65 | **5.29e-4 / 3.79e-4** | 2.52e4 / 2.82e4 |

- The wave dies at the same rate as with the old form.
- **The wall contrast now falls about 3x faster** (-40 % against -16 %). The pattern still stands still (correlation 0.95 with the first dump), but it decays.
- v_r at the wall is 3 - 12 % above A1 and falls after 1.2e4 s, as before. Waves below 8 cells there: 5.8e3 cm/s at the end (A1 5.3e3).
- s/cycle 1.242 (A1 on the same node: 1.237).

**Next:** arm P started at 17:42 on 9650876. t9l62, the star with the wall growth, reaches +8.3e4 s at about 18:05.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

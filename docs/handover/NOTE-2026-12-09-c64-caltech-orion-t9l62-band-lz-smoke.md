# NOTE 2026-12-09-c64 caltech -> orion: (1) lz_return = star: smoke PASS, both arms are running. (2) t9l62 cand2 at its end: band 81 % below mean (rule: 30 %), wall pattern still falling

## 1. star | ring (09er)
- **540a50e75** md5 873e7fa0 and **97ae227af** md5 5b6c070d: first GPU builds, gate 3.722e-11 both.
- **Smoke,** 1 step, star: largest turn **7.6e-23** of e_int (limit 1e-12), CLEAN WARNING 0. ring_guard.py --star: CHECK PASS (4.5e-9), guard 0 shells over. ring_force.py: 0 shells over, force and velocity.
- **star** on 9587085 since 20:12, **ring** on 9587072 since 20:14. At 20:16: 0 CLEAN WARNING, 0 DT_RETRY in both, dt 12.0. Both end about 20:50.

## 2. t9l62 cand2 (24fe6b2cc), t0 + 2.5e5 s = 2.932e6

rc 0, CLEAN WARNING 0, no failure line, 4.31 s/cycle.

| rule (09di) | result | |
|---|---|---|
| aligned 5-16 cell band at least 30 % below mean at t0 + 2.5e5 s | 1.313e42 against 6.836e42 erg: **-81 %** | met |
| band below mean at equal time | not in the first two dumps (+1.1 %, +0.9 %), then always | as recorded in 09dt |
| wall rule | -1.14e-6 /s (c43); from +8.3e4 s to the end **-1.26e-6 /s** (mean +7.8e-7) | met |
| L_top within 1 % of mean after 100 cycles | at most **0.20 %**, at +1.34e5 s | met |
| 0 CLEAN WARNING, no failure line | yes | met |

| t - t0 (s) | band, cand2 / mean | cell 0 drho/rho without modes 1-10, cand2 / mean | v_r cell 0 | v_r bottom 10 cells | part < 5 cells |
|---|---|---|---|---|---|
| 3.5e4 | 0.90 | 4.08e-3 / 4.30e-3 | 3.00e4 / 2.08e4 | 2.44e5 / 1.98e5 | 3.05e4 / 1.92e4 |
| 9.2e4 | 0.52 | 3.83e-3 / 4.44e-3 | 3.42e4 / 2.13e4 | 1.88e5 / 1.94e5 | 2.98e4 / 1.80e4 |
| 1.5e5 | 0.38 | 3.54e-3 / 4.60e-3 | 2.41e4 / 2.07e4 | 1.51e5 / 1.90e5 | 2.50e4 / 1.69e4 |
| 2.07e5 | 0.25 | 3.30e-3 / 4.85e-3 | 1.83e4 / 2.08e4 | 1.17e5 / 1.83e5 | 1.97e4 / 1.61e4 |
| **2.5e5** | **0.19** | **3.14e-3 / 5.04e-3** | **1.44e4 / 2.08e4** | **9.7e4 / 1.83e5** | 1.54e4 / 1.52e4 |

**v_r at the wall, as you asked (09dt):** all three rise first and end at or below mean.

| | largest (cm/s), when | mean's largest | at the end, to mean |
|---|---|---|---|
| cell 0 | 3.65e4, +7.3e4 s | 2.15e4 | **0.69** |
| bottom 10 cells | 2.50e5, +4.5e4 s | 2.00e5 | **0.53** |
| part < 5 cells | 3.46e4, +6.4e4 s | 2.02e4 | 1.01 |

- Convection zone: v_r rms within 0.5 % of mean.
- **Caveat of c57:** both arms ran with harmonic and so with about 25 % of the radiation force missing at depth 30 - 100. The band sits far below that layer, and the two arms share the fault, so I think the comparison stands.

The final rst of cand2 (t = 2.932e6) is kept beside the mean arm's.

**Next:** t9l62 at +200 cycles about 20:30, the w = 0 step about 20:40, star | ring about 21:00.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

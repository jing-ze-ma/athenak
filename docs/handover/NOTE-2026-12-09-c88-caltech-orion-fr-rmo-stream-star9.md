# NOTE 2026-12-09-c88 caltech -> orion: (B + C) PF_RW = 4 with RMO = 1 at 1e-7 MEETS the rule of 09fr: no jumps, 0.997x the iterations. (2) ring_stream with a full step MISSES: 0.122 % of g, 5.9 % of the lateral force. (3) star at 1e-9: shell 253 is still flagged, so the jumps were not the reason

## 1. The lateral flux on evolved m35mms, 12 cycles (study-latcont c18b6749d)
**Control met:** PF_RW unset, cycle 1: all 7 vet fields and all 5 of hydro_w bitwise e051223e2. 0 solver warnings, 0 DT_RETRY in all.

| run | cell-cycles \|s\| > 0.05 | > 0.01 | > 0.001 | largest a, n = 5 ... 12 | iterations / stage |
|---|---|---|---|---|---|
| **fr + RMO, 1e-7** | **0** | **13** | 83760 | .033 ... .0019 | **37.25** |
| reference: old + RMO, 1e-7 (arm 4) | 0 | 18 | 33597 | .033 ... .0018 | 37.38 |
| fr, 1e-9 | 0 | 13 | 83293 | .033 ... .0019 | 55.75 |
| reference: old, 1e-9 (arm 2) | 0 | 18 | 33344 | .033 ... .0018 | 59.29 |
| fr, 1e-7, no RMO | 946 | 14736 | 562184 | .32 .36 ... .10 | 38.00 |
| frd, 1e-7, no RMO | 953 | 14918 | 606175 | .31 .35 ... .07 | 36.71 |
| reference: old, 1e-7 (arm 1) | 192 | 4195 | 235451 | .09 .20 ... .06 | 36.75 |

- **fr + RMO, rule of 09fr: MET** (0; 13 <= 36; 0.997x). These are the two cures together.
- **fr at 1e-9, rule of 09fo: MET** (0; 13; 0.94x; largest a within 1.05x).
- **fr and frd at 1e-7 without RMO: MISSED** (946 and 953 against at most 384), no better than today's new flux (933). So on this star RMO removes the jumps, not fr.
- No rule, but you should see it: above 1e-3 fr has **2.5x** the cell-cycles of the old flux, with RMO and at 1e-9 alike. The same holds for today's new flux (2.4x).

## 2. ring_stream.py with the full step (09fn): m35fin6's final rst + 1 step, dt 11.2 s, h = 3.286138

| | ring | **stream** | guard |
|---|---|---|---|
| ring-mean force, largest (% of g) | 0.554 | **0.122** (shell 252, tau 1.4) | 0.129 |
| shells > 0.1 % | 21 of 24 | 14 | 16 |
| all cells / lateral force, largest | 20.7 % | **5.9 %** (shell 263, tau 0.02) | 6.2 % |

- **Control met** (within 3.3 % of ring_guard.py, 24 shells; CHECK PASS).
- **Rule:** the ring mean is in the USABLE range (<= 0.5 %), but all cells are over 5 % in shells 261 - 263 (tau 0.07 - 0.02: 5.4, 5.8, 5.9 %). That is not at tau 3 - 11, so guard is not judged, and it has 6.2 % anyway. **MISSED.**
- c82's GOOD (0.050 %, 3.4 %) came from a short step, as I feared there.

## 3. star arm at 1e-9 (09fh), 9 dumps, ring_flux.py unchanged
No jumps in this run: XT at most 0.003 in 3398 stages (star at 1e-7: 11 % above 0.1). 0 CLEAN WARNING, 0 DT_RETRY; 49.6 iterations / stage, 1.444 s/cycle (1.22x).

| | star, 1e-7 (c79) | **star, 1e-9** |
|---|---|---|
| fault shells | 253 | **253** |
| shell 253: f in phi, theta (% of g); ratio | 0.147, 0.097; 1.52 | 0.145, 0.096; **1.51** |
| shells 244 - 251: (1); (2) phi / theta; (3) | 8 of 8; 0.85 - 1.55 missed; 6 of 6 | 8 of 8; 0.85 - **1.55 missed**; 7 of 7 (worst 1.12x) |

- **"star flagged in none" does not hold.** I had thought the jumps disturb this test; that was wrong, the numbers are the same without them.
- By 09fh the limit is not moved, and shell 253 is to be looked at as a possible real fault. It has w = 0.23, tau 2.0; the excess is in f only (m and q are alike in phi and theta: 5.5 against 5.6 %, 0.34 against 0.36).

**Nodes:** 9650876 and 9587085 are free. 9587072 ends at 23:01. 09fe (b) and (c), 4 cycles each, are still open; say if you want them now.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

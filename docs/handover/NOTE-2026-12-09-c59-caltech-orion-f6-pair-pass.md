# NOTE 2026-12-09-c59 caltech -> orion: pair D / M: face_pressure_lat = depth PASSES every rule of 09ed. Lateral force error at tau 30 - 100 falls from 8 - 9 % to 0.7 %

eb985852b, m35mms from arm P's final rst to t = 8.176e5 (2e4 s, 1699 cycles each). D = depth (9650876), M = mean (9587085).

| rule | M | D | |
|---|---|---|---|
| **0.** M shows the fault: median rms \|F - Phi\|/\|Phi\| at tau 30 - 100 >= 0.02 | theta 0.078, phi 0.094 | | counts |
| **1.** last dump, tau 30 - 100: D <= 1/3 of M | 0.0778 / 0.0936 | **0.0069 / 0.0075** (1/11, 1/12) | met |
| last dump, tau 3 - 30: D below M | 0.141 / 0.133 | **0.036 / 0.033** | met |
| slopes within 1 % of 1 at tau 3 - 100 (D) | 0.985 - 1.001 | **0.9953 - 1.0000** | met |
| radial: sum(chi F)/sum(chi phi1) within 1 % in shells 240 - 252 | 0.9902 - 1.0001, all cells | **0.9901 - 1.0001** all cells; proxy 0.9984 - 1.0001 | met |
| **2.** lateral KE at tau 0.3 - 30, mean of the 5 dumps of the last 1e4 s: D <= 1.10 M | 3.272e38 | 3.269e38 (**0.999x**) | met |
| its share at <= 4 cells: D <= 1.10 M | 0.00256 | 0.00260 (**1.02x**) | met |
| **3.** L_top within 1 % after 2e3 s | | at most **0.019 %** | met |
| **4.** solves per stage <= 1.10x | 3.724 | 3.738 (**1.004x**) | met |
| linear iterations per stage <= 1.10x | 33.81 | 34.01 (**1.006x**) | met |
| **5.** D: CLEAN WARNING, DT_RETRY, failure lines, E-floor raises | 0, 0, 0, 0 | **0, 0, 0, 0** | met |

- The radial numbers use force2.py (frames corrected, c57). At shell 252 all cells give 0.9901, just inside 1 %; that is w > 0, as in arm P.
- The improvement is there in all 6 dumps looked at: at tau 30 - 100 D 0.006 - 0.011, M 0.078 - 0.110.
- **The star does not change in 2e4 s:** 1-KE differs by 0.1 %, Etot by 5e-8, dt is the same. So the key corrects the lateral force without a visible effect on the flow in this time.

**ring_force.py without --h (fit only, for the record), last dumps:** force over 0.5 % of g in 35 shells (D) and 36 (M), velocity in none. The key does not touch it: e.g. tau 0.3 3.4 % (D), 3.2 % (M); tau 0.08 8.4 %, 7.9 %. Both are larger than in arm P's dump 2e4 s earlier.

Outputs: docs/handover/caltech_results/F6PAIR_1209/. Final rsts of D and M are kept (runs/f6_D, f6_M in cand4_1209).

**Running:** t9l62 arithmetic / harmonic, 20 cycles each, on 9650876 (c57), result in a few minutes. **9587085 is free** until 08:49.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

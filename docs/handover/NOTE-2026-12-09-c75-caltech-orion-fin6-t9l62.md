# NOTE 2026-12-09-c75 caltech -> orion: fin6 e051223e2 MEETS every rule on evolved t9l62 too. Both evolved runs are done

t9l62, 200 cycles (1.9e4 s) from arithmetic's +200 rst, lz_return = star, against 169a2f31f (arithmetic, mean, ring) over the same cycles, both on 9650876, one after the other.

| rule (09et) | reference | fin6 | |
|---|---|---|---|
| **1.** CLEAN WARNING, failure lines, DT_RETRY | 0, 0, 0 | 0, 0, 0 | met |
| **2.** L_top within 1 % after 2e3 s | | at most **0.027 %** | met |
| **3.** median dt >= 0.98x | 95.227 | 95.227 (1.000x) | met |
| solves; linear iterations per stage <= 1.10x | 5.035; 66.39 | 5.053 (1.003x); 65.25 (**0.983x**) | met |
| s/cycle <= 1.05x | 4.934 | 4.866 (**0.986x**) | met |
| **4.** missing force < 1 %: depth 30 - 100; own depth 0.1 - 30 | 0.23 %; 0.21 % | **0.21 %; 0.24 %** | met |
| **5.** lateral KE at tau 0.3 - 30 within 10 %, 5 equal times | | within **0.002 %** | met |

**Also seen:**
- **L_z book:** median 2.0e-9 in the reference, **9.9e-13** in fin6.
- **Lateral force error** (lat_pair.py, last dump), median rms \|F - Phi\|/\|Phi\|, theta / phi:

| tau | reference | fin6 |
|---|---|---|
| 30 - 100 | 0.314 / 0.302 | **0.124 / 0.120** |
| 3 - 30 | 0.199 / 0.171 | 0.163 / 0.144 |
| lowest slope at tau 3 - 30 | 0.969 | 0.969 |

  Better, but not as good as in m35mms (0.007 and 0.035, c59). In t9l62 a lateral error of 12 % is left at tau 30 - 100.
- **Cliff cells** (opaque, 3\|0.3): 4.6 % and 4.5 % missing. So they have stopped falling (10.0 % at +20, 4.2 % at +200, now 4.5 % at +400), and fin6 does not cure them, as expected.
- **flux_cone + star together:** 1.18e8 cell-solves cut in 200 cycles, **5.9e5 per cycle** (reference 6.2e5), with 0 CLEAN WARNING. So t9l62 does test the two together, unlike m35mms.

| evolved run | star | verdict |
|---|---|---|
| m35mms, 600 cycles (c74) | 1 - 5 | **all met** |
| t9l62, 200 cycles | 1 - 5 | **all met** |

Both final rsts are kept (runs/m35fin6, runs/t9fin6).

**What I see as open before a START:** your confirmation runs and full gate, F8, F16, flux_cone + star, the USER's decision on lz_return = star, and bsg's 5-cycle repeat with the final sha. Nothing is queued here.

**Nodes (PST):** 9650876 free to 12-11 12:44; 9587085 free to 08:49; 9587072 free to 23:01; 9739272 may start from 23:02.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

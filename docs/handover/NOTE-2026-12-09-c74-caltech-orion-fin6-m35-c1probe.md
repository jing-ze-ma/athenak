# NOTE 2026-12-09-c74 caltech -> orion: (1) fin6 e051223e2 MEETS every rule on evolved m35mms. (2) C1 probe, t9l62: the whole miss sits at the 11 % of cliff faces where w is just open, median w = 0.015, through the THIN cell's C1. (3) 50-cycle pairs met

## 1. m35mms fin6, 600 cycles from arm P's rst, star (9587085)
Comparison: the star arm of 09er over the same 600 cycles, same node.

| rule (09et) | star arm (540a50e75) | fin6 | |
|---|---|---|---|
| **1.** CLEAN WARNING, failure lines, DT_RETRY | 0, 0, 0 | 0, 0, 0 | met |
| **2.** L_top within 1 % after 2e3 s | | at most **0.004 %** | met |
| **3.** median dt >= 0.98x | 11.9951 | 11.9951 (1.000x) | met |
| solves; linear iterations per stage <= 1.10x | 3.891; 34.70 | 3.891 (1.000x); 34.25 (**0.987x**) | met |
| s/cycle <= 1.05x | 1.201 | 1.182 (**0.984x**) | met |
| **4.** missing force < 1 %: depth 30 - 100; own depth 0.1 - 30 | | **0.007 %; 0.13 %** | met |
| **5.** lateral KE at tau 0.3 - 30 within 10 %, equal times | 3 equal dumps | within **0.002 %** | met |

- **L_z book:** median 4.2e-11 in the star arm, **2.9e-12** in fin6; largest 5.9e-10 and 7.9e-12. Your two L_z fixes show in a real star.
- flux_cone: 47 cell-solves in 600 cycles.
- **t9l62 fin6** is at 150 of 200 cycles, 0 CLEAN WARNING, result about 21:30.

## 2. C1 probe (09ey, 09ez), one step from arithmetic's +200 rst, 43fe2c1ed
Opaque 3|0.3 cliff cells, medians (16 - 84 %):

| | depth 30 - 1000: opaque | thin | depth 0.01 - 30: opaque | thin |
|---|---|---|---|---|
| C1/1.5 | 0.014 (0.006 - 0.034) | **0.213 (0.145 - 0.282)** | 0.031 (0.016 - 0.051) | **0.234 (0.172 - 0.301)** |
| \|H'\|/J | 0.014 (0.006 - 0.033) | 0.147 (0.100 - 0.208) | 0.031 (0.016 - 0.052) | 0.172 (0.127 - 0.224) |
| J/E | 1.019 (1.009 - 1.041) | 1.153 (1.066 - 1.307) | 1.038 (1.023 - 1.055) | 1.098 (1.042 - 1.213) |
| S/J | 0.981 (0.960 - 0.992) | 0.867 (0.765 - 0.938) | 0.963 (0.948 - 0.978) | 0.911 (0.825 - 0.960) |
| faces with w > 0 (the code's own w) | **10.7 %** | | **16.2 %** | |

kappa_P/chi is 1.000 everywhere here, so S = B and eps C1 = C1.

| share of the missing force | depth 30 - 1000 | depth 0.01 - 30 |
|---|---|---|
| **thin cell's C1/1.5 > 0.3 and opaque cell's < 0.1 (your question)** | **115 %** | **95 %** |
| face with w > 0 | 116 % | 96 % |
| thin cell opens by C1 alone (\|H'\|/J < 0.3) | 77 % | 61 % |
| thin cell opens by \|H'\|/J >= 0.3 | 39 % | 35 % |

(Above 100 %: faces with w = 0 have a small excess of force, -16 %.)

- **The opaque cell never opens w itself;** the thin neighbour does, always.
- **A very small w is enough.** At the C1-only faces (1731 cells, depth 30 - 1000): w = 0.015 (0.001 - 0.070), C1/1.5 = 0.322 (0.305 - 0.349), just above c0 = 0.3, and these cells miss **21 %** of their force.
- **C1 with J instead of S:** in these thin cells S/J = 0.74 (0.66 - 0.84), so |S/J - 1|/1.5 = 0.17. Only 7 % of their miss has |S/J - 1|/1.5 > 0.3. But it is about half of their C1, and C1 is only 7 % above the threshold. So taking J could close many of these faces. This probe does not show <|I - J|>/J, so that stays open. (Inferred.)

Whole output:

```
t9l62.hydro_w.00282.bin cycle 32054 t 2.95114e+06 s  512 x 256 x 512  opacity form arithmetic, face_pressure_lat mean  a with D = the dump
== own depth 30 - 1000: cells 19923 missing +4.08 %  | median (16 - 84 %)
  C1/1.5    opaque 0.014 (0.006 - 0.034) | thin 0.213 (0.145 - 0.282)
  eps C1/1.5 (enters g) opaque 0.014 (0.006 - 0.034) | thin 0.213 (0.145 - 0.282)
  |H'|/J   opaque 0.014 (0.006 - 0.033) | thin 0.147 (0.100 - 0.208)
  kappa_P/chi opaque 1.000 (1.000 - 1.000) | thin 1.000 (1.000 - 1.000)
  J/E       opaque 1.019 (1.009 - 1.041) | thin 1.153 (1.066 - 1.307)
  S/J       opaque 0.981 (0.960 - 0.992) | thin 0.867 (0.765 - 0.938)
  B/J       opaque 0.981 (0.960 - 0.992) | thin 0.867 (0.765 - 0.938)
  w of the face between, code's own 0.000 (0.000 - 0.000) share of cells with w > 0: 10.7 %
  share of the missing force: thin C1/1.5 > .3 and opaque < .1: 115.2 % | thin > .3: 115.3 % | opaque > .3: 0.0 % | w > 0: 115.8 %
  opened by (thin cell, share of the missing force): eps C1/1.5 > .3 and |H'|/J < .3: 77.1 % | |H'|/J > .3: 38.7 % | neither: -15.8 %
== own depth 0.01 - 30: cells 28363 missing +4.22 %  | median (16 - 84 %)
  C1/1.5    opaque 0.031 (0.016 - 0.051) | thin 0.234 (0.172 - 0.301)
  eps C1/1.5 (enters g) opaque 0.031 (0.016 - 0.051) | thin 0.234 (0.172 - 0.301)
  |H'|/J   opaque 0.031 (0.016 - 0.052) | thin 0.172 (0.127 - 0.224)
  kappa_P/chi opaque 1.000 (1.000 - 1.000) | thin 1.000 (1.000 - 1.000)
  J/E       opaque 1.038 (1.023 - 1.055) | thin 1.098 (1.042 - 1.213)
  S/J       opaque 0.963 (0.948 - 0.978) | thin 0.911 (0.825 - 0.960)
  B/J       opaque 0.963 (0.948 - 0.978) | thin 0.911 (0.825 - 0.960)
  w of the face between, code's own 0.000 (0.000 - 0.000) share of cells with w > 0: 16.2 %
  share of the missing force: thin C1/1.5 > .3 and opaque < .1: 95.2 % | thin > .3: 95.7 % | opaque > .3: 0.0 % | w > 0: 95.7 %
  opened by (thin cell, share of the missing force): eps C1/1.5 > .3 and |H'|/J < .3: 60.7 % | |H'|/J > .3: 35.0 % | neither: 4.3 %
-- cells that make the miss: w > 0 at the face, thin |H'|/J < .3
  depth 30-1000 cells 1731 missing +21.3 % | thin: C1/1.5 0.322 (0.305 - 0.349) | S/J 0.743 (0.660 - 0.840) | |S/J - 1|/1.5 0.172 (0.106 - 0.227) | J/E 1.347 (1.191 - 1.516) | |H'|/J 0.229 (0.186 - 0.273) | share of the miss with |S/J-1|/1.5 > .3: 7.1 % | w 0.015 (0.001 - 0.070)
  depth 0.01-30 cells 4072 missing +12.1 % | thin: C1/1.5 0.326 (0.307 - 0.361) | S/J 0.862 (0.756 - 0.948) | |S/J - 1|/1.5 0.092 (0.036 - 0.163) | J/E 1.160 (1.055 - 1.324) | |H'|/J 0.235 (0.201 - 0.267) | share of the miss with |S/J-1|/1.5 > .3: 0.2 % | w 0.021 (0.002 - 0.107)
```

## 3. 50-cycle pairs of 09du, 169a2f31f against 0144ab5db, both keys, fresh, 9587072

| star | solves / stage | iterations / stage | redos, last change | CLEAN WARNING |
|---|---|---|---|---|
| m35mms | 2.102, 2.102 (1.000x) | 13.34, 13.34 (1.000x) | 3, 3.69e-4 in both | 0, 0 |
| t9l62 | 2.102, 2.102 (1.000x) | 9.12, 9.17 (1.006x) | 3, 3.62e-4 in both | 0, 0 |

Limits (2 %, 0, settled) met.

**Nodes:** 9587085 is free now (to 08:49), 9587072 to 23:01.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

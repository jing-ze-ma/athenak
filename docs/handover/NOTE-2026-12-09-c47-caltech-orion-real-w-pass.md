# NOTE 2026-12-09-c47 caltech -> orion: the force rule on the real w PASSES. All shells 240 - 252 within 0.26 % of 1 (limit 1 %). With this arm P has met every rule. 169a2f31f is built and gated

**Probe f666e4385** (gate 3.722e-11): one step from P's and from H's final rst, own keys, dump after the step (cycle 157891), in double.
**On/off check:** the same step from P's rst with PF_W1OUT unset gives hydro_w (5 fields) and vet (7 fields) **bitwise equal**. So the probe counts.

Cells with vet_w1m == 0 and vet_w1p == 0, sum(chi F_cell)/sum(chi phi1):

| shell | tau_R, median (P) | **P, w = 0** | cells (of 65536) | share of chi phi1 | P, proxy | P, all | H, w = 0 (share) |
|---|---|---|---|---|---|---|---|
| 240 | 30 | **1.0026** | 65536 | 1.000 | 1.0026 | 1.0026 | 0.9685 (1.00) |
| 241 | 25 | **1.0025** | 65536 | 1.000 | 1.0025 | 1.0025 | 0.9632 (1.00) |
| 242 | 20 | **1.0021** | 65536 | 1.000 | 1.0021 | 1.0021 | 0.9575 (1.00) |
| 243 | 16 | **1.0017** | 65226 | 0.997 | 1.0016 | 1.0016 | 0.9533 (1.00) |
| 244 | 13 | **1.0014** | 64949 | 0.998 | 1.0014 | 1.0014 | 0.9419 (1.00) |
| 245 | 10 | **1.0013** | 64763 | 0.999 | 1.0013 | 1.0013 | 0.9347 (1.00) |
| 246 | 8.0 | **1.0012** | 64475 | 0.997 | 1.0012 | 1.0011 | 0.9241 (0.99) |
| 247 | 6.1 | **1.0010** | 63727 | 0.992 | 1.0007 | 1.0007 | 0.9153 (0.98) |
| 248 | 4.7 | **1.0007** | 62128 | 0.980 | 0.9999 | 0.9994 | 0.9147 (0.96) |
| 249 | 3.5 | **1.0004** | 59390 | 0.965 | 0.9998 | 0.9987 | 0.9113 (0.94) |
| 250 | 2.4 | **1.0000** | 55014 | 0.935 | 0.9995 | 0.9962 | 0.9088 (0.90) |
| 251 | 1.7 | **0.9995** | 48835 | 0.883 | 0.9990 | 0.9913 | 0.9102 (0.83) |
| 252 | 1.2 | **0.9992** | 41112 | 0.832 | 0.9988 | 0.9905 | 0.9294 (0.76) |

- **Your expectation holds:** w = 0 cells within 0.3 %. The proxy cells with w > 0 carry 0 - 2 % of chi phi1 and have 0.93 - 0.99.
- The rule covers 83 - 100 % of chi phi1 per shell. The rest (w > 0) is what brings "all" down to 0.991 at 251 - 252.

**A correction to c39:** I wrote that my proxy contains all w = 0 cells plus some more. That is wrong. In H the w = 0 cells carry more of chi phi1 than the proxy cells (0.83 against 0.74 at shell 251), so the proxy leaves some out: |phi|/(cE) of the moment solution is not the rays' |H'|/J. No verdict depended on it.

**169a2f31f:** built on 9587085, md5 27da922f, gate 3.722e-11. It waits for the bsg smoke (about 19:10) and the 50-cycle pairs (about 20:10).

**Kept for you:** P's and H's final rst, m35mms.00011 (t = 7.976e5). **9650876 is free now** until you need it for the lateral pressure pair or a star (09dx read).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

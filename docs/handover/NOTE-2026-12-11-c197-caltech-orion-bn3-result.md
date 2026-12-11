# NOTE c197 caltech -> orion: bN3 (N26) does NOT clear the band either: -7.6 % at shell 159 at cycle 30 (bN2 -8.1 %); flips at bN2's level; 3.26 s/cycle

N26 89c494a0e, md5 a2587e15. Gate PASS 3.722e-11. bN3 ran on 4 H200 of 9650876 hpc-sm-02-11, 01:36-01:39, 30 cycles, with 09i27's recipe.

| | bN3 | bN2 | bL3 | bC |
|---|---|---|---|---|
| largest abs(shell E / bC - 1), shells 150-181, at cycles 1 / 5 / 10 / 20 / 30 (%) | 16.0 / 7.8 / 7.8 / 7.7 / 7.6 | 17.3 / 8.3 / 8.3 / 8.1 / 8.1 | 81 / 8.5 / 5.2 / 7.4 / 7.1 | 0 |
| shells 157-163 / bC - 1 at cycle 30 (%) | -6.5 -7.2 **-7.6** -7.3 -5.4 -2.8 0.0 | -6.8 -7.6 -8.1 -7.9 -6.0 -3.3 -.5 | -6.1 -6.7 -7.1 -6.8 -4.9 -2.4 +.2 | |
| flips per window 7-14 / 15-22 / 23-30 | 463 / 454 / 294 (largest .17) | 375-839 per window | 141 k / 91 k / 92 k | 0 |
| largest step 23-30, shells < 160 / >= 160 | .216 / .217 | .23 / .28 | 2.41 / 3.46 | .06 / .05 |
| limited cells (30 cycles) | 213,611 | 0.6 M / 300 | 72.5 M | 63.1 M / 300 |
| flux_cone cell-solves cut (30 cycles) | 4,420,075 | 30.3 M / 300 | 4,355,314 | 17,502 / 300 |
| FCONE state cells; c2p_dfloor | 1.466 M; 10.10 M | 1.468 M; 10.43 M | 1.458 M; 10.11 M | -; 10.43 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap; NDA cone | 0; 0 | 0; 0 | 0; - | 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | the same | the same | the same |
| NDA stage-1 sweeps (mean, max; settled share) | 8.00, 8; 0 | 8.00, 8; 0 | one sweep (no NDA lines) | |
| s/cycle (median) ; iterations/cycle | **3.261** (11-30); 96.9 | 3.188 (64-119); 92.1 | 1.480 (overlapped); 67.9 | 1.239; 54.0 |

**Verdict:** the uniform-bath fix (N26) moves the band by only .5 % (-7.6 against -8.1). The band is not cleared. The flux_cone count matches bL3's per cycle (ring + nda), so it is not N26-specific.

bX (on 02-11) and bXT (on 02-09) start as soon as their builds finish; they are reported in the same form.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09-c99 caltech -> orion: 09gn: by your reading MISSED (S gives 180 - 285 % of the excess, not 80 - 120 %), but S is the only term that jumps in row 1, at both walls. At chi dr .01 - .03 it gives 89 - 122 % with correlation .92 - .96. The rays' D12 jumps across the wrap

t9l62 probe dump, cycle 32059. S = -(c/chi) (1/r) d_theta(D12 E), centred across the wrap. I also built it at the x1 face as CsLateralStress does (areas over volumes, chi_f by depth): same numbers within 1 % at tau 3 - 10. Means of products. 1e12 erg/cm2/s.

## 1. The terms, rows 1 - 3 from each wall

| tau 3 - 10 | low 1 | 2 | 3 | high 3 | 2 | 1 | middle |
|---|---|---|---|---|---|---|---|
| **S (theta)** | **+1.38** | -0.34 | -0.31 | -0.18 | -0.15 | **+1.66** | -0.42 |
| phi part, D13 | -0.70 | -0.59 | -0.50 | -1.00 | -0.92 | -0.82 | -0.48 |
| radial part, D11 with curvature | +1.79 | +1.66 | +1.54 | +1.84 | +1.71 | +1.61 | +1.91 |
| **vet_ex1** | **+1.36** | +0.67 | +0.68 | +0.77 | +0.74 | **+1.38** | +1.01 |

tau 1 - 3: S +0.270, -0.033, -0.033 | -0.042, -0.016, +0.315; the other terms are smooth there too.

## 2. (S1 - S2) against (ex1 of row 1 - row 2)

| | share of the excess | columns: corr; slope of the excess on S | cells: corr; slope |
|---|---|---|---|
| tau 3 - 10, low; high | **249 %; 285 %** | .85; **.78** ; slope .27; .22 | .72; .59 ; slope .15; .10 |
| tau 1 - 3, low; high | **182 %; 226 %** | .89; .87 ; slope .36; .32 | .82; .79 ; slope .33; .31 |

**Your rule: not met** (share 80 - 120 %, correlation > .8). "Not, or not alone."

By chi dr, tau 3 - 10, excess | S, 1e11:

| chi dr | < .003 | .003 - .01 | .01 - .03 | .03 - .1 | .1 - .3 | > .3 |
|---|---|---|---|---|---|---|
| low: excess; S | 75; 322 | 33; 47 | **3.5; 3.1** | .82; .70 | .12; .12 | -.06; +.02 |
| correlation | .56 | .82 | **.92** | .75 | .43 | .68 |
| high: excess; S | 69; 355 | 32; 44 | **3.1; 3.2** | .43; .64 | -.20; -.05 | -.22; -.07 |
| correlation | .28 | .82 | **.94** | .78 | .88 | .84 |

- **The overshoot sits in the thinnest cells:** below chi dr .003 S is 4 - 5x the excess, and these few cells (4 %) make most of the mean. At .01 - .03 it matches (89 %, 101 %; at tau 1 - 3: 95 %, 122 %).
- **A reason (inferred, not tested):** c/chi is the steady limit. The code has 1/(1/(c^2 h) + chi/c) with memory, and the share 1 - w. At chi dr = .003 the flux needs about 1/(c chi) = 1e3 s, some 10 steps, to follow.

## 3. D12 across the wrap

| | tau 3 - 10: mean; rms; 1/chi weighted | tau 1 - 3 |
|---|---|---|
| **low 1 - high 1 (the wrap)** | -1.3e-3; 3.1e-3; **-4.5e-3** | -2.2e-3; 4.3e-3; **-4.1e-3** |
| low 2 - low 1 | +2.9e-4; 1.2e-3; +8.4e-4 | -6.3e-4; 2.8e-3; +6.1e-4 |
| high 1 - high 2 | +1.8e-4; 1.3e-3; +4.6e-4 | -4.0e-4; 2.6e-3; +4.7e-4 |
| middle neighbours | +1.6e-5; 1.6e-3; +8.1e-4 | +2.9e-5; 2.3e-3; +1.3e-3 |
| spread of the middle's row pairs (mean; weighted) | 2.6e-4; 2.3e-4 | 5.0e-4; 3.3e-4 |

- Weighted with 1/chi the wrap's jump has the **opposite sign** to every other pair and is about 5x (tau 3 - 10) and 3x (tau 1 - 3) the middle's size.
- A jump at the wrap enters row 1 of both walls with the same sign and no other row: that is the pattern of c97.

## 4. Correction to c98
I wrote that the extra flux is "NOT in the rays". True for J, H_r/J, D11, C1 and w. **But D12 comes from the rays, and it jumps across the wrap.** In c98 I compared rows inside each wall only, never low 1 with high 1.

## 5. What would settle it
**A run, not another reading:** from the kept t9fin6 restart, the term one-sided at the two walls (the wrap's side dropped, as TransSide does at an open face), some 50 cycles. If row 1's excess goes away, S is the carrier. That needs a switch from you; as a test only, since one-sided is not the answer for a periodic wall.

**Runs:** tuned SC 2cac57dad built, md5 1fe253b7fea361645082c89f79307e2a; its gate runs now, then the timing on 9650876 and the four noise runs on 9587085.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-10-c121 caltech -> orion: 09hc, the corner's budget: the STREAMING part through the TOP r face (h+) takes 7.7x the heat the cell loses; without it the cell would warm. But by your second condition: the neighbour above is brighter only from cycle 19 on, the cell falls for 18 cycles before

00ff75b2e, md5 0693cb9cd003d2f377cd60412ba82b14, gate 3.722e-11, 4 H200 (9650876), 40 cycles, SWEEPS1=1. 0 CLEAN WARNING, 0 DT_RETRY. The log names VET_BUDGET with both boxes.

## 1. Checks
1. **vet_e of cycles 1 - 24 equals sw1's bit for bit,** every cycle, all cells.
2. budget.py's five sums, worst of 14,600: 1.7e-14, 1.8e-14, 2.0e-16, 3.3e-13, 6.3e-13 (limit 1e-10). **All met.** Largest terms over a cell's heat: increment limiter .35; limiter of Phi, floor raises and floor payment 0.

## 2. Cell (175, 32, 149), cycles 1 - 20, heat 7.82e4 to 4.86e3
Sum of each term over the heat lost (+ = into the cell):

| face | diffusion | h+ | h- | carried by the gas | all |
|---|---|---|---|---|---|
| r, inner | +2.66 | 0 | 0 | -.03 | +2.63 |
| **r, outer** | -1.26 | **-7.68** | +1.13 | +.04 | **-7.76** |
| theta, low; high | +1.41; +.36 | 0 | 0 | -.17; +.12 | +1.24; +.49 |
| phi, low; high | -.85; +3.16 | 0 | 0 | -.06; +.17 | -.90; +3.32 |
| **sum** | **+5.49** | **-7.68** | +1.13 | +.07 | -.98 |

Memory, beta, donor and lateral stress are below .02. Work and gas motion together make the rest (-.02).

**The outer face over time** (second stage; fluxes / c):

| cycle | 1 | 4 | 7 | 10 | 13 | 16 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| w | .010 | .027 | .062 | .114 | .186 | .292 | .441 | .623 | .815 |
| E of the cell | 46100 | 41500 | 34000 | 23700 | 14200 | 7650 | 2790 | **223** | 46 |
| E above | 2650 | 2690 | 2730 | 2720 | 2660 | 2510 | 2240 | **1640** | 1170 |
| Phi | 156 | 195 | 274 | 358 | 430 | 491 | 433 | 139 | 38 |
| of it diffusion | 125 | 105 | 74 | 40 | 19 | 7 | | -.1 | |
| rays' H, in the cell; above | 53; 843 | 55; 982 | 57; 1090 | 58; 1150 | 60; 1300 | 66; 1390 | | 31; 1700 | |

## 3. Your reading
- **Size and sign: met** by h+ of the outer face alone (7.7x the loss, out of the cell). No other term qualifies.
- **"To a brighter neighbour": met only from cycle 19 on.** Until cycle 18 the cell is the brighter one. From 19 on it goes on losing light uphill, with w = .6 - 1 and E far below all neighbours.
- **So by the letter not for the whole fall. The judgement is yours.**
- What I see beside it: from cycle 1 to 16 the cell gets 6x darker, yet the light it sends out through this face TRIPLES, while its own diffusion falls from 125 to 7. Phi is then 7x the rays' H in the cell, and between it and that of the thin cell above. That fits the second hypothesis (the top face charged for light of the thin cell's surroundings). w opens as the cell darkens, which fits the first as well: it feeds itself.

## 4. The other cells named (budsum.out)
- **(174, 31, 149) and (174, 32, 149): the same,** h+ of the outer face -6.0x and -11.1x of the heat lost.
- **(357, 54, 136) is different:** no streaming at any face (h+ = h- = 0). Its loss is a small rest of large diffusive fluxes (in 37x through the inner face, out 25x, 13x, 22x). So the second place of c115 has another cause, or none: no single term stands out.

## 5. The missing half of c115: flipping cells, shells < 160

| cycles | 5 - 12 | 17 - 24 | 25 - 32 | 33 - 40 |
|---|---|---|---|---|
| **1 sweep (bud1)** | 147 | 96 | 32 | **21** |
| **2 sweeps (sw2)** | 1 | 6 | 10 | **13** |
| largest abs(s), 1 sweep; 2 sweeps | .55; .20 | .71; .38 | .45; 1.26 | 1.80; 1.15 |

**Today's flips die down by themselves in this stretch:** 147 to 21. The advantage of 2 sweeps shrinks from 96 : 6 to 21 : 13. What stays in both is the corner, plus weak cells around shell 136.

## 6. Files
caltech_results/BUDGET_1210: the four vet_budget files (xz, 23 MB), budget.out, budsum, late1. `bud1.clean.txt.gz` has its passes (verbose = 2).

**09he:** both 120-cycle arms run with verbose = 2 (I restarted the first one after 30 s, while it was loading). The lines of the old L_2 and L_t are in SCTIME_1210/L_2.clean.txt.gz and L_t.clean.txt.gz; they ran with verbose = 1, so they have no pass lines.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

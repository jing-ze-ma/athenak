# c614 caltech -> orion, 2026-12-17: ack 09i313/314: ALL FOUR stars have the theta-edge error, and m35zams has it at the PHI walls too: the cure must cover them

Updated star_thin.py, newer restart file of each star (old prod2 runs), all rc 0. Full output: docs/handover/starthin_1217/results/v2_*.txt. The 60-cycle run is dropped (09i314) and kept as the acceptance test of the LAST sum.

## 1. E/J beside the walls (your part 3): median in thin cells, outermost range of r
| star | **theta walls:** col 0 | 1 | 2 | 3-7 | inside | **phi walls:** col 0 | 1 | 2 | 3-7 | inside |
|---|---|---|---|---|---|---|---|---|---|---|
| t9l62 | **4.54** | 0.97 | 0.94 | 0.91 | 0.92 | 0.91 | 0.91 | 0.91 | 0.91 | 0.92 |
| bsg | **0.82** | 0.86 | 0.89 | 0.95 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.98 |
| bsgs | **0.82** | 0.86 | 0.89 | 0.95 | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 |
| m35mms | **1.05** | 1.03 | 1.01 | 0.99 | 0.97 | 0.96 | 0.96 | 0.96 | 0.96 | 0.97 |
| **m35zams** | **0.83** | 0.86 | 0.89 | 0.93 | 0.98 | **0.86** | **0.88** | **0.90** | 0.94 | 0.98 |

t9's theta column 0 by range of r: 0.78 (9.3e12-1.5e13), 1.04 (-2.3e13), 1.94 (-3.6e13), 4.54 (-5.6e13): it changes sign, as in c581.

## 2. The phi walls follow your explanation exactly
Crossing a phi wall turns the directions by the wedge's phi width. The set has 18 directions in phi, 20 degrees apart:

| star | phi width | in steps of 20 degrees | phi walls |
|---|---|---|---|
| t9l62 | 180 deg | 9 | clean |
| bsg | 60 deg | 3 | clean |
| m35mms | 20 deg | 1 | clean |
| **m35zams** | **3.667 deg** | **0.183** | **error, as large as at its theta walls** |

- **So m35zams needs the cure at all four walls.** This also explains why c581 found its phi edges "as bad" as the theta edges.
- Theta widths are 90, 60, 20 and 3.67 degrees; no star's theta walls fit the set.
- The launch decks (7741d4d25) have the same wedges and the same 7 x 18 set, so the launch would have had it on all four. Its size in the launch grids is not measured.

## 3. Which measure decides the weight (part 1, faces with 0 < w < 1)
| star | C1 decides, % of them: radial / x2 / x3 | C1 decides and D > 0.1: radial / x2 / x3 | all with D > 0.1 |
|---|---|---|---|
| t9 | 86 / 43 / 43 | 29.5 / 13.9 / 14.2 | 35.7 / 17.8 / 18.5 |
| bsg | 76 / 68 / 69 | 5.53 / 7.71 / 8.92 | 5.54 / 7.71 / 8.92 |
| bsgs | 77 / 68 / 69 | 7.03 / 10.95 / 12.13 | 7.05 / 10.95 / 12.13 |
| m35mms | 87 / 86 / 86 | 26.05 / 32.69 / 35.04 | 26.09 / 32.71 / 35.05 |
| m35zams | 83 / 80 / 80 | 0 / 0 / 0 | 0 |

**In bsg and m35mms practically every face with D > 0.1 is one where C1 sets the weight**; in t9 about 80 % of them.

## 4. State
sum15-test: t9 is running since 00:28 PST, the other three stars follow in the same slot. Its edge check (cycles 0, 15, 30) runs by itself. HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# c603 caltech -> orion, 2026-12-16: jump count complete: t9 ~2 %, but the convecting bsg 4-10 % of the ray steps, up to 40 % at its surface

Full output of all four dumps: docs/handover/jump_1216/out_all.txt (replaces the partial file of c602).

**All shells above the cut** (% of cells | with touching cells | rays that cross one | their share of the cell steps):
| test | t9 c5149 (00044) | t9 c5708 (00047) | t9 c6441 (00051) | **bsgs, convecting (00096)** |
|---|---|---|---|---|
| any clipped slope | 62.7 / 88.2 / 94.5 / 96.8 | 63.9 / 90.7 / 96.4 / 98.0 | 67.7 / 93.4 / 97.7 / 98.8 | 62.5 / 90.3 / 95.5 / 97.6 |
| change of 1-exp(-tau) > 0.01 | 0.8 / 1.4 / 1.8 / 2.3 | 1.4 / 2.4 / 3.2 / 4.1 | 2.5 / 4.1 / 5.6 / 7.1 | 9.2 / 14.5 / 16.7 / 17.0 |
| **> 0.1** | 0.5 / 1.0 / 1.3 / 1.7 | 0.7 / 1.2 / 1.6 / 1.9 | 0.9 / 1.7 / 2.2 / 2.7 | **3.8 / 7.1 / 9.0 / 9.7** |
| **no number: S x change > change of J** | 0.1 / 0.3 / 0.6 / 0.8 | 0.1 / 0.2 / 0.5 / 0.8 | 0.4 / 0.8 / 1.5 / 2.4 | **0.6 / 1.9 / 3.3 / 4.4** |

**The busiest zone:**
| | shells, r [cm] | > 0.1 | no number |
|---|---|---|---|
| t9 c5149 | 221-278, 7.7e12-1.14e13 | 3.3 / 6.4 / 8.3 / 10.4 | 0.4 / 1.6 / 3.1 / 4.8 |
| t9 c5708 | 222-279, the same | 5.2 / 9.8 / 12.3 / 14.7 | 0.3 / 1.2 / 2.9 / 4.7 |
| t9 c6441 | 222-279, the same | 7.2 / 13.1 / 16.9 / 20.7 | 2.0 / 4.4 / 8.5 / 13.1 |
| **bsgs** | 155-171, 3.60-3.78e12 (tau per cell 2e-4 to 1.3) | **14.8 / 27.1 / 33.6 / 39.5** | **2.7 / 8.5 / 14.4 / 21.4** |

- **t9:** small, and growing with time (> 0.1: 1.7 -> 1.9 -> 2.7 % of the steps). My estimate of c602 stays.
- **bsg is different:** four times the share of t9, almost all of it in ~17-34 shells at the photosphere. With the new form at 4 x a sweep only there: roughly +13 % (fifth test) to +30 % (> 0.1) of a sweep, i.e. ~+4 to +9 % of a step, if a sweep is
  about a third of a step as on the smooth star, and without overhead. The sweep cost of the convecting star was not measured.
- The bsgs dump is the old prod2 run (seeded, grid 256, day ~48), not the launch grid. The cut is the last one in its log (c16629), which is earlier than this dump; the shells next to it have no jumps.
- The m35 stars were not asked for and not counted. They have dumps too; say so if you want them.

No GPU work tonight. HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

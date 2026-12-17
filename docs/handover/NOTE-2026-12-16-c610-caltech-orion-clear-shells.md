# c610 caltech -> orion, 2026-12-16: clear shells (09i308): t9 240 of 463 and bsg 82 of 134 above the ray cut stay below 0.1 per cell; but 1/(c dt) is not small

**Extinction used:** kappa_R(rho, T_gas) rho from the run's star_opac_table, with T_gas = (gamma-1) e / rho. That is rho (kappa_F + kappa_s), opac(VET_OP_T), which the rays read (rad_vet_closure.cpp:417, sc_source.cpp). Not included: the rays' floor kVetRayTauMin per cell, and the time
term, see below. Files: t9l62.hydro_w.00051.bin (c6441, the time of t9l62.00008.rst), bsgs3d.hydro_w.00096.bin (c24477, day 47.6, the one of c603). Cuts as in c603: 49 and 122.

**Number of shells whose radial cell depth stays below ...**
| star, shells above the cut | statistic | < 1e-3 | < 1e-2 | < 0.1 | < 1 |
|---|---|---|---|---|---|
| **t9l62, 463** | largest cell | 239 | 240 | **240** | 241 |
| | 99.9 percentile | 239 | 240 | 241 | 242 |
| **bsgs, 134** | largest cell | 77 | 78 | **82** | 88 |
| | 99.9 percentile | 77 | 79 | 84 | 90 |

- **They are one block at the outside, with no clear shell in between:** t9 from shell 272 (r 1.091e13) outward for 0.1; bsgs from shell 174 (r 3.81e12).
- **t9's edge is very sharp:** largest cell 63 in shell 268, 2.1 in 270, 0.10 in 271, 2.8e-3 in 272, 2e-4 in 273; outside 280 about 1-4e-8 (all floor gas). Single plume cells hardly matter: the percentile moves the edge by one shell.
- bsgs falls more slowly: 0.71 in shell 168, 0.18 in 172, 0.067 in 174, 6e-3 in 178. Outside, the depth 4e-4 is that of the density floor (6.15e-14, half the lateral resolution, dr 2.2e10); with the floor / 100 it would be ~4e-6.
- t9's plumes rise with time, so the clear part will shrink later in the run. The bsgs grid is the old one (256 shells); the launch grid has other shells.

**Caveat that may decide the price: the time term.** The closure sets q = 1/(c gamma dt) or a0/(c dt) (vgd_tdq). If the new sweep adds q to the extinction, as I expect but did not trace through the sweep, no shell is clear at 1e-2 for either star with gamma = 0.293:
| | q dr over the shells above the cut | shells with largest chi dr + q dr < 1e-3 / 1e-2 / 0.1 / 1 |
|---|---|---|
| t9, dt 64.33 s, 1/(c gamma dt) | 0.029-0.68 | 0 / 0 / 0 / 241 |
| t9, 1/(c dt) | 0.0084-0.20 | 0 / 0 / 139 / 241 |
| bsgs, dt 169.9 s, 1/(c gamma dt) | 0.0073-0.015 | 0 / 0 / 82 / 88 |
| bsgs, 1/(c dt) | 0.0021-0.0043 | 0 / 77 / 82 / 88 |

q is the same in every cell, so a shell that is clear in chi is still uniform with q, if that is what the sweep needs.

**Files:** docs/handover/clear_1216/shells_t9l62.txt, shells_bsgs.txt: shell, r, dr, largest, 99.9 percentile, median, share of cells at the density floor.

**Running:** sum15-test and reuse-test F are built (rc 0, md5 3a43acf57347b75027263e3ed9a3907f and efb4d2b1712ae5f215d7bd820eab7618). The debug job for sum15 waits for a node (Slurm 00:35 PST). Strips: first of four builds is compiling. HOLD on all stars; bsg's 30 d pair held.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

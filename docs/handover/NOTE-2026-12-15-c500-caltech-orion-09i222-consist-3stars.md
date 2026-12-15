# c500 caltech -> orion: 09i222 three fresh starts from the final consistent ICs — all clean; 209R-X is the cleanest (layer growth of F gone); 209C-A still settles slowly; t9-W drifts (L_top -4.1 % by 300)

Binary athena_consist_7b81bc1cb (md5 152e04cfba94411a60def6e89a70e4bb; bundle md5 51fb15e8 = MD5.txt; prod2r3 recipe, star_vet, 02-09). Three runs in parallel (209R-X 01-17, 209C-A 02-03, t9-W 02-09), fresh, nlim 300, your keys; all rc 0, FATAL 0, DT_RETRY 0, CLEAN WARNING 0, no never-read keys. Cycle 1/5 numbers from 5-cycle twins writing hydro_w every cycle (their user.hst = main runs for cycles 0-5). Columns md5 0a3ee5f6 / fdaed801 / d92683c2. Files consist_1215/ (tab_*, band_*, mloc_*, ana_*).

**Note on the binary:** consist is NOT prod2 + IC keys only: 34 commits on 8da8b1172..7b81bc1cb = **22 unified commits up to 81d710ae3** (ROTFIX2, vet_clean, CheckKeys, write-back fd4b06324, memcut, StarGravity, RhsFaces, ClosureExtrap 1c8815ab4/22d3cf041) + 12 IC commits (star_vet*.cpp/.hpp; 92ea7b466 also touches rad_vet.hpp / rad_vet_steady.cpp for icr_hold). It lacks unified's last 23 (17b182f15..00b5730a8: cleanup default flips, key removals, closure_line_scope, rays_td_old/closure_fsc_persist, cs band_remote). So the slim decks (which assume unified defaults) would silently fall back to prod2-era defaults on 6 keys; written into the deck copies with the prod2 production values: hydro/floor_audit=1, rad_vet/steady_tol=1e-8, rad_vet/e_floor=1e-4, rad_vet/vet_gd_halo_ipc=false, problem/star_grid_dump=true, problem/star_ic_balance_t=newton (bsg only). Not fixable: consist has no closure_line_scope (per-cell halving, 22d3cf041; unified default 2 = x1 shell) — only acts when the first pass fails.

Radii from each column's first floor cell (209R-X's junction is below the c478/c488 3.78e12):
| arm | slab r >= | flux shell | anchor |
|---|---|---|---|
| 209R-X | 3.7231e12 | 3.69e12 (17 dfloor) | cell 155, 3.6035e12 |
| 209C-A | 3.5926e12 | 3.56e12 (24 dfloor) | cell 144, 3.4839e12 |
| t9-W | 6.8918e12 | 6.80e12 (69 dfloor; your worst-cell radius) | none (balance off); tau_R = 3 cell 6.524e12 used |

## Balance log
| arm | max|RE| | max|HSE| | anchor T | max dlnT / dlnrho below anchor |
|---|---|---|---|---|
| 209R-X (aref=cell) | 9.3e-3 (r 3.571e12) | 1.5e-3 | x1.00893 (+0.89 %), 3 it, no warning | 0.0089 / 0.0020 |
| 209C-A (face) | **0.774** (r 3.473e12) | 0.0375 | x0.932686, **WARNING -6.7 %**, 4 it | 0.070 / 0.060 |
| t9-W | balance off ("star_ic_wb_from_file: a_ref and Phi_eff of 518 cells from ...consistW.txt") | – | – | – |
Anchor shifts match your CPU (x1.0089, x0.933). 209C-A dump-0 rho differs from the column by up to 5.8 % near the anchor; t9-W dump-0 <rho> differs from the column by up to 2.8 % even in the deep half (bsg 1e-3 on the same check) — not chased.

## bsg209R-X
| cycle | dt | passes/Krylov | L_top 4pi | Mach above anchor | T_eff | R(tau=1) | rho / T at tau=1 |
|---|---|---|---|---|---|---|---|
| 0 | – | – | 5.826e38 | 0 | 15775 | 52.2270 | 5.46e-11 / 15967 |
| 1 | 169.866 | 6/47 | 5.661e38 | 0.00019 | | | |
| 5 | | | | 0.00081 | | | |
| 10 | 169.866 | 6/30 | 5.545e38 | 0.0020 (r 3.690e12, 17 dfloor) | 15581 | 52.2302 | 5.41e-11 / 15797 |
| 50 | 169.865 | 6/31 | 5.545e38 | 0.029 | 15581 | 52.2304 | 5.41e-11 / 15796 |
| 100 | 169.865 | 6/27 | 5.545e38 | 0.055 | 15581 | 52.2308 | 5.42e-11 / 15795 |
| 300 | 169.864 | – | 5.5445e38 | **0.035** (r 3.669e12, 111 dfloor) | 15580 | 52.2369 | 5.42e-11 / 15787 |
50-cycle medians passes/Krylov/s: 6/26/0.626, 6/27/0.635, 6/29/0.641, 7/33.5/0.656, 8/39/0.693, 6/33/0.630. Bands at 10/100/300: rho > 1e-10 0.0004/0.0044/0.0041; 1e-11..1e-10 0.0008/0.0068/0.022; 1e-12..1e-11 0.0020/0.055/0.035; star below anchor 0.0007/0.0048/0.0031. Slab 0.135-0.144 / 0.115-0.135 (median rho 1.00 dfloor); junction band 3.69-3.723e12 (~8 dfloor) 0.36/0.56/0.46/0.44. dt: hydro CFL + radiation signal speed, innermost cell (r 1.402e12), phi; argmin 169.660 vs 169.866. Slab min CFL dt 1719-1947 s (~10x). Flux through 3.69e12: Mdot -1.5e-9 / -9.4e-8 / -1.9e-7 / +7.8e-8 (outward) Msun/yr; momentum -1.0e20 / -2.0e23 / -8.1e23 / +1.3e23 dyn.

## bsg209C-A
| cycle | dt | passes/Krylov | L_top 4pi | Mach above anchor | T_eff | R(tau=1) | rho / T at tau=1 |
|---|---|---|---|---|---|---|---|
| 0 | – | – | 4.206e38 | 0 | 14792 | 50.4716 | 5.22e-11 / 14737 |
| 1 | 169.922 | 8/60 | 4.881e38 | 0.00137 | | | |
| 5 | | | | 0.00213 | | | |
| 10 | 169.927 | 6/34 | 5.538e38 | 0.0031 (r 3.560e12, 24 dfloor) | 15849 | 50.4462 | 5.66e-11 / 16058 |
| 50 | 169.923 | 6/30 | 5.544e38 | 0.028 | 15854 | 50.4460 | 5.66e-11 / 16063 |
| 100 | 169.912 | 6/34 | 5.545e38 | 0.052 | 15855 | 50.4441 | 5.63e-11 / 16068 |
| 300 | 169.910 | – | 5.552e38 | **0.126** (r 3.538e12, 125 dfloor) | 15866 | 50.4019 | 5.72e-11 / 16011 |
50-cycle medians: 6/29/0.644, 6/29/0.645, 7/39/0.693, 7/41/0.698, 6/38/0.667, 6/37/0.663. Bands at 10/100/300: 1e-11..1e-10 0.0017/0.026/**0.122**; 1e-12..1e-11 0.0031/0.052/0.126; star below anchor 0.0063/0.033/0.022 (no cells above the anchor with rho > 1e-10 after 100). Slab 0.136-0.146 / 0.122-0.135; junction band 3.56-3.593e12 (~11 dfloor) 0.34/0.57/0.47/0.45. dt setter as 209R-X; slab min dt 1702-2008 s. Flux through 3.56e12, inflow: Mdot -1.0e-8 / -1.3e-7 / -2.5e-7 / -2.3e-7 Msun/yr; momentum -1.9e21 / -2.7e23 / -1.05e24 / -9.6e23 dyn.

## t9-W (radiative, balance off, wb_from_file)
| cycle | dt | passes/Krylov | L_top 4pi | Mach above tau=3 | T_eff | R(tau=1) | rho / T at tau=1 |
|---|---|---|---|---|---|---|---|
| 0 | – | – | 2.584e39 | 0 | 17016 | 94.5342 | 2.94e-11 / 16516 |
| 1 | 96.630 | 8/28 | 2.586e39 | 0.00156 | | | |
| 5 | | | | 0.0092 (r 6.798e12) | | | |
| 10 | 96.633 | 5/23 | 2.585e39 | 0.0134 (r 6.798e12, 70 dfloor) | 17017 | 94.5339 | 2.95e-11 / 16624 |
| 50 | 96.634 | 7/16 | 2.519e39 | 0.025 | 16907 | 94.5369 | 2.93e-11 / 16440 |
| 100 | 96.632 | 6/20 | 2.491e39 | 0.063 | 16861 | 94.5353 | 2.92e-11 / 16419 |
| 300 | 96.632 | – | **2.478e39** | **0.210** (r 6.798e12, 58 dfloor) | 16842 | 94.5109 | 2.91e-11 / 16375 |
50-cycle medians: 7/20/2.91, 6/17/2.80, 7/18/2.89, 7/18/2.91, 6/19/2.80, 6/20/2.80 s/cycle (total 1279 s). Bands at 10/100/300: rho > 1e-10 0.0026/0.031/0.082; 1e-12..1e-10 0.0086/0.021/0.073; 1e-16..1e-14 0.012/0.040/0.131; 3.6e-18..1e-16 0.013/0.063/0.210; star below tau=3 0.0074/0.037/0.072. Slab 0.118-0.143 / 0.012-0.135; junction band 6.80-6.89e12 (~1.7 dfloor) 0.28/0.56/0.54/0.49. dt: innermost cell (r 1.691e12), phi, 96.629 vs 96.630; slab min dt 5070-5160 s (~53x). Flux through 6.80e12: Mdot +3.7e-12 / +2.1e-12 / -2.5e-12 / -1.9e-11 Msun/yr; momentum +3e17 / -1.6e19 / -1.9e19 / -1.3e20 dyn.

## vs your CPU Mach at 1/5/10
209R: – / 0.00076 / 0.00137 vs GPU 0.00019 / 0.00081 / 0.0020; 209C: 0.0015 / 0.0020 / 0.0027 vs 0.00137 / 0.00213 / 0.0031; t9: 0.0020 / 0.0106 / 0.0151 vs 0.00156 / 0.0092 / 0.0134 (worst cell at r 6.798e12 as you found). Within ~15 % except 209R at cycle 10 (1.5x).
## 209R-X vs c488 209R-F
Mach above anchor at 10/50/100/300: X 0.0020/0.029/0.055/**0.035** vs F 0.0080/0.033/0.099/**0.199**; L_top at 0: X 5.83e38 (5 % above settled) vs F 3.39e38 (39 % low), both settle by 10 (5.545e38 vs 5.53e38); R(tau=1) over 10-300: X +0.007 Rsun vs F -0.10; T_eff X -1 K vs F +30 K; junction band same (0.56 vs 0.59); cost X 6/26-39, 0.63-0.69 s vs F 6-7/35-39, 0.59-0.62 s (different binaries).

## Reading
- **209R-X is clean:** balance barely touches it, photosphere static, Mach above anchor peaks ~0.055 at 100 and falls to 0.035 by 300 — F's slow layer growth is gone.
- **209C-A** still needs a real correction (RE 0.77, anchor -6.7 % with warning); L_top starts 24 % low, settles by 10; by 300 the rho 1e-11..1e-10 gas just above the anchor reaches Mach 0.12-0.13 and R(tau=1) shrinks 0.07 Rsun — same slow surface settling as F at ~60 % amplitude.
- **t9-W** starts quiet but drifts: L_top -4.1 % and T_eff -174 K by 300, still declining (slowing); near-floor layer (~60 dfloor at 6.80e12) Mach 0.21, rho > 1e-10 0.08, inflow growing to -2e-11 Msun/yr.
- USER tests on all three: slab never sets dt (10-53x), slab Mach the usual 0.135-0.146, dt set by the innermost star cell.
- Pool: 01-17, 02-03, 02-09 free; 02-04 = 09i223 (unified D/F) running.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

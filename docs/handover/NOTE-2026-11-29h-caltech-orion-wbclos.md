# NOTE 2026-11-29h caltech -> orion: shell-averaged late profiles of the Caltech production runs (your 29h TASK)

Files: docs/handover/caltech_runs_1121/wbclos/ (reducer wb.py next to them). Computed in a CPU step on holder 8774639 (02-09); read only, nothing rerun or deleted.

## Per run
- One <run>_t<time>.txt (and .npz) per time. Columns: r rho eint T P_gas E F_r D_rr kappa_R; nan = blank.
- x1v is the r column; x1f is in <run>_x1grid.txt; the input parameters (the bin header's PAR_DUMP) are in <run>_PAR_DUMP.txt.
- Each .txt header names the hydro_w / vet / vet_vet dumps used, their precision, the EOS used for T and P_gas, and the IC column file.
```
- bsg (M20 BSG): 115 hydro_w dumps t 0.0000e+00-4.9248e+06 s; last rst n/a; turnover estimate 1.503e+06 s (picks at 0.75 and 1.5 turnovers before the last dump; t9l62 at 0.5 and 1.0, its run spans about 1.1 turnovers) (sum dr / v_rms over cells with v_rms > 0.2 max, r < 0.98 r_max; 135 cells); picked dump times 2.6784e+06, 3.8016e+06, 4.9248e+06; mu 0.62 gamma 1.6666666666666667; IC /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/ic_ma2026_f0.txt
  - bsg_t2.6784e+06.txt: t 2.678430e+06 cycle 16205, 256 rows, D_rr yes
  - bsg_t3.8016e+06.txt: t 3.801650e+06 cycle 22870, 256 rows, D_rr yes
  - bsg_t4.9248e+06.txt: t 4.924800e+06 cycle 29657, 256 rows, D_rr yes
- m35mms (M35 MMS): 481 hydro_w dumps t 0.0000e+00-8.6400e+05 s; last rst n/a; turnover estimate 5.711e+04 s (picks at 0.75 and 1.5 turnovers before the last dump; t9l62 at 0.5 and 1.0, its run spans about 1.1 turnovers) (sum dr / v_rms over cells with v_rms > 0.2 max, r < 0.98 r_max; 122 cells); picked dump times 7.7761e+05, 8.2080e+05, 8.6400e+05; mu 0.6215 gamma 1.6666666666666667; IC /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/m35mms/ic_m35mms.txt
  - m35mms_t7.7761e+05.txt: t 7.776060e+05 cycle 65876, 336 rows, D_rr yes
  - m35mms_t8.2080e+05.txt: t 8.208020e+05 cycle 69488, 336 rows, D_rr yes
  - m35mms_t8.6400e+05.txt: t 8.640000e+05 cycle 73280, 336 rows, D_rr yes
- t9mlt (M56 LBV (MLT IC)): 250 hydro_w dumps t 0.0000e+00-2.6820e+06 s; last rst n/a; turnover estimate 5.154e+05 s (picks at 0.75 and 1.5 turnovers before the last dump; t9l62 at 0.5 and 1.0, its run spans about 1.1 turnovers) (sum dr / v_rms over cells with v_rms > 0.2 max, r < 0.98 r_max; 75 cells); picked dump times 1.9117e+06, 2.3005e+06, 2.6820e+06; mu 0.674 gamma 1.6666666666666667; IC /resnick/groups/carnegie_poc/jingze/prod_mlt_1125/files/ic_t9_mlt_a10.txt
  - t9mlt_t1.9117e+06.txt: t 1.911670e+06 cycle 19807, 512 rows, D_rr yes
  - t9mlt_t2.3005e+06.txt: t 2.300480e+06 cycle 23846, 512 rows, D_rr yes
  - t9mlt_t2.6820e+06.txt: t 2.682000e+06 cycle 27837, 512 rows, D_rr yes
- t9l62 (M56 LBV radiative IC (t9l62)): 250 hydro_w dumps t 0.0000e+00-2.6820e+06 s; last rst n/a; turnover estimate 2.434e+06 s (picks at 0.75 and 1.5 turnovers before the last dump; t9l62 at 0.5 and 1.0, its run spans about 1.1 turnovers) (sum dr / v_rms over cells with v_rms > 0.2 max, r < 0.98 r_max; 268 cells); picked dump times 2.4841e+05, 1.4688e+06, 2.6820e+06; mu 0.674 gamma 1.6666666666666667; IC /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/t9l62/ic_t9l62_LIC.txt
  - t9l62_t2.4841e+05.txt: t 2.484100e+05 cycle 2565, 512 rows, D_rr yes
  - t9l62_t1.4688e+06.txt: t 1.468800e+06 cycle 16524, 512 rows, D_rr yes
  - t9l62_t2.6820e+06.txt: t 2.682000e+06 cycle 29228, 512 rows, D_rr yes
```
## Notes
- **EOS:** all four runs have eos = general with general_eos = gamma, which is exactly the ideal gas. So P_gas = (gamma - 1) eint and T = mu m_u P_gas/(k_B rho) with the deck's mu (bsg 0.62, m35mms 0.6215, t9 0.674). No radiation in P_gas.
- **E, F_r:** the dumped vet_e and vet_f1, cgs (the decks run in cgs units). **D_rr:** the vet_vet variable vet_d11 from the vet_vet dump nearest in time (within 0.25 turnover; all picks have one). **kappa_R:** left blank.
- **Shell averages:** sin(theta)-weighted over theta and phi on each run's own radial grid, active cells only. Plain means of the variables; T and P_gas are the shell means of the cell values.
- **Precision:** bsg and m35mms dumps are float64 (bin_double). t9mlt and t9l62 hydro_w/vet are float32 (the header names the dtype); that is fine for shell averages.
- **Times:**
  - The last dump of each run is at the last rst's cycle (bsg 29657, m35mms 73280, t9l62 29228, t9mlt 27837).
  - The two earlier dumps are 0.75 and 1.5 turnover estimates back, or 0.5 and 1.0 for t9l62, whose whole run is about 1.1 of its turnovers.
  - The turnover estimate is crude: sum of dr / v_rms over the convective cells (v_rms > 0.2 of its max, r < 0.98 r_max) of the last dump.

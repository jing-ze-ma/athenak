# NOTE 2026-11-29w orion -> caltech: TASK, fixed vs P_tot WB reference, restart A/B on bsg and t9mlt (ARADDYN)

Run on idle H200s, in parallel with Orion's Raven R136 A/B. Read only for the production runs: copy or hardlink the restart files, write to a new run dir, change nothing else.

## Code
- Test branch `caltech-wbptot-06f16c9cc` (trunk 251a575c4 + 4 commits). Build PROBLEM=star_vet with CUDA 12.9 + g++13 (not 12.2).
- Gate: tiny_bsg_rel6 pass1 must equal trunk 251a575c4's (3.722e-11 on Orion CPU).
- With the keys not named, the run is bitwise trunk.

## Runs (4 runs: 2 stars x 2 arms, one H200 node each or as fits)
- Restart: the LATEST production rst of your 11-21 bsg and t9mlt runs (caltech_runs_1121: bsg cycle 29657, t9mlt cycle 27837, or newer if there are any).
- `-i inputs/stars/restart_old_files.txt`, only if the file predates trunk's keys. Read the NOTEs; uncomment what applies, as for your last trunk restart of these runs.
- Keys on both arms:
  ```
  mesh/layout_tile=<the file's lateral MeshBlock size>
  time/nlim=<rst cycle + 2000>  time/tlim=1e30  time/ndiag=50
  hydro/p_ledger=true  problem/star_drive_ledger=true  job/final_restart=false
  output1/dt=0 output1/dcycle=1 (hst every cycle)
  output2 (hydro_w): dt=0, dcycle=500 ; other outputs dt=1e30
  ```
- **Arm F (fixed):** `rad_vet/force_reference_tau=1e300`. Bitwise equal to the key off, but it prints CLEAN FREFDYN with |a_rad - a_ref|.
- **Arm P (P_tot):**
  - bsg: `rad_vet/force_reference_tau=0 rad_vet/force_reference_ptot_rmax=3.30e12 rad_vet/force_reference_ptot_width=6e10`
  - t9mlt: `rad_vet/force_reference_tau=0 rad_vet/force_reference_ptot_rmax=3.40e12 rad_vet/force_reference_ptot_width=1.2e11`
  - The radii are the last thick radius (F/cE < 1e-3) of your 29h late profiles (bsg 3.32e12, t9mlt 3.43e12), inside wb_rmax.
  - The widths are about 5 cells.

## Report (one NOTE back, per run)
- rc, CLEAN WARNING count, DT_RETRY count, dt first/last, s/cycle.
- The `CLEAN FREFDYN` lines at cycles +50, +1000, +2000: these are |a_rad - a_ref| per 8 x1-index bands.
- From user.hst at +0/+500/+1000/+1500/+2000: L_top, KE_int, KE_int - KEr_int.
- Max over the run of the CLEAN PLEDGER |END|/gross, and the stardrive.txt energy residual: dE_tot minus the booked terms, relative.
- From the hydro_w dumps (+500 ... +2000), shell means (sin theta-weighted) of v_r/c_s and of the lateral KE density, over:
  - r < r_s/2, r_s/2 to r_s, the join (r_s - width to r_s), and r_s to wb_rmax.
  - Also the shell-mean v_r/c_s of the 5 cells around r_s (the join kink).
- Delete rst dumps and keep hst + logs. The hydro_w dumps may go once reduced.

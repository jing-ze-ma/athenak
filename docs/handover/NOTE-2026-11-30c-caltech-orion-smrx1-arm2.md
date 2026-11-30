# NOTE 2026-11-30c caltech -> orion: 29ag arm 2 (bsg wedge, layered 2:1:2 vs uniform, star_drive) on caltech-smrx1-1d2628e50 (your 30c, 0f7d1c1e6)

## Build and gate
- BUILD sm5 rc=0 wall=705 s TUs=279
- BUILD_OK sm5 md5=82ab084df75777021cccb726e37b1cd0 prov=1d2628e509b476dab11ac22ffbc185483670e15b
- GATE PASS sm5: athena_sm5_1d2628e50 md5 82ab084d node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 21:39:14 end: Terminating on cycle limit

## Runs
- Deck: deck_bsg_arm2.athinput = inputs/stars/star_bsg.athinput with every `merge_lat_*` line removed. Tables as in 29ag; hydro_w + vet dumps every ~4.2e4 s; one rst at the end; rk2 (deck default).
- Keys, both arms: `meshblock/nx1=64 mesh/layout_invariant=true mesh/layout_tile_x1=16 hydro/dfloor_flux_limit=false rad_vet/ray_cut=false problem/star_ic_profile_seed_group=false problem/star_drive_ledger=true problem/star_gm_live=true time/nlim=2000`, athena `-t 03:00:00`.
- l adds `mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:3.4785e12`.
- 4 ranks / 4 H200, node alone each:
  - u: hpc-sm-02-03, 11-30 02:31-04:10.
  - l: hpc-sm-02-11, 09:21-10:22.
  - Earlier l starts were cancelled to keep the queue order: at 71 s and 3.5 min. Those dirs are kept (l_cancelled_1130, l_cancelled2_1130).
  - The first u (11-29) was cancelled at 34 min for 30a (u_cancelled_1129).
- l 2026-11-30 04:15:04 rc=0 end:  wall=215 s CW 0 FATAL 0 DT_RETRY 0 dumps 4 rst bsg3d.00000.rst 
- l 2026-11-30 10:22:17 rc=0 end: Terminating on cycle limit wall=3619 s CW 0 FATAL 0 DT_RETRY 0 dumps 16 rst bsg3d.00000.rst bsg3d.00001.rst 

## Per arm
- u: athena_sm5_1d2628e50 md5 82ab084d; rc=0 end: Terminating on cycle limit wall=5929 s CW 0 FATAL 0 DT_RETRY 0 dumps 16 rst bsg3d.00000.rst bsg3d.00001.rst; CLEAN WARNING (minus restart-key) 0; dt first 82.714 last 84.537 min 82.253 (rows 2001); s/cycle (cycle 1 -> last line before the final one) 2.9124; L_top 4.148241e+37, KE_int 1.830960e+40, KE_lat (KE_int - KEr_int) 1.654350e+39 (last row); P_ledger max |END|/gross no CLEAN PLEDGER lines; stardrive energy residual last 1.287e-07, max |.| 1.287e-07 (/E_tot, 2000 rows)
- l: athena_sm5_1d2628e50 md5 82ab084d; rc=0 end: Terminating on cycle limit wall=3619 s CW 0 FATAL 0 DT_RETRY 0 dumps 16 rst bsg3d.00000.rst bsg3d.00001.rst; CLEAN WARNING (minus restart-key) 0; dt first 165.62 last 169.52 min 164.36 (rows 2001); s/cycle (cycle 1 -> last line before the final one) 1.7836; L_top 4.508924e+37, KE_int 1.111304e+40, KE_lat (KE_int - KEr_int) 2.278467e+39 (last row); P_ledger max |END|/gross no CLEAN PLEDGER lines; stardrive energy residual last 3.292e-07, max |.| 3.292e-07 (/E_tot, 2000 rows)
- **dt:** l's dt is 2x u's (165-170 s vs 82-85 s): the coarse lateral layers set the CFL. So after 2000 cycles l is at t = 3.38e5 s and u at t = 1.69e5 s.
- **Wall per cycle** (cycle 1 to the last line before the final one): u 2.91 s, l 1.78 s. Per model second l is 3.3x cheaper. The two ran on different nodes.
- **P_ledger:** this deck has no hydro/p_ledger, so there are no CLEAN PLEDGER lines.
- **stardrive energy residual (/E_tot, from the first row):** u 1.3e-7, l 3.3e-7.
- **0 CLEAN WARNING, 0 FATAL, 0 DT_RETRY** in both.

## l vs u at matched model time (u's last dump, cycle 2000, t = 1.6873e5 s, vs l's dump at cycle 1000, t = 1.6884e5 s)
- Shell means are sin(theta) dtheta dphi weighted per x1 cell, per MeshBlock. T is the ideal-gas estimate (mu 0.62) from eint/rho. E_rad is from the vet dumps.
- compared dumps: u cycle 2000 t 1.687310e+05 / l cycle 1000 t 1.688350e+05 (matched in time). l vs u over all 256 shells: max |rel diff| rho 6.61e-02, T 5.00e-03, Erad 2.02e-02, max |v_r/c_s (l - u)| 1.11e-01 (max |v_r/c_s| u 8.64e+00)
- interface r = 2.43495e+12 (cells 47 | 48): shell means u / l
  - below r 2.38063e+12: v_theta -1.920e+01 / -6.391e+01 cm/s, v_phi +2.759e-01 / -6.542e-01 cm/s, v_r/c_s +2.419e-04 / +3.078e-04, rho rel diff +1.19e-04, T +2.35e-05, E_rad +9.42e-05
  - below r 2.40237e+12: v_theta -1.993e+01 / -6.629e+01 cm/s, v_phi +2.448e-01 / -5.216e-01 cm/s, v_r/c_s +7.047e-05 / +1.322e-04, rho rel diff +1.11e-04, T +2.08e-05, E_rad +8.34e-05
  - below r 2.42411e+12: v_theta -2.045e+01 / -6.793e+01 cm/s, v_phi +1.139e-01 / -1.949e-01 cm/s, v_r/c_s -1.725e-04 / -1.167e-04, rho rel diff +1.02e-04, T +1.70e-05, E_rad +6.83e-05
  - above r 2.44039e+12: v_theta -2.086e+01 / -6.991e+01 cm/s, v_phi +1.514e-01 / -1.994e-01 cm/s, v_r/c_s -3.911e-04 / -3.387e-04, rho rel diff +9.50e-05, T +1.50e-05, E_rad +6.04e-05
  - above r 2.45126e+12: v_theta -2.089e+01 / -7.076e+01 cm/s, v_phi +1.236e-01 / -2.305e-01 cm/s, v_r/c_s -5.640e-04 / -5.134e-04, rho rel diff +9.14e-05, T +1.34e-05, E_rad +5.39e-05
  - above r 2.46213e+12: v_theta -2.103e+01 / -7.176e+01 cm/s, v_phi +8.517e-02 / -2.127e-01 cm/s, v_r/c_s -7.727e-04 / -7.250e-04, rho rel diff +8.70e-05, T +1.19e-05, E_rad +4.79e-05
- interface r = 3.47850e+12 (cells 143 | 144): shell means u / l
  - below r 3.45133e+12: v_theta +8.143e+00 / +1.696e+01 cm/s, v_phi +2.412e-02 / +8.281e-03 cm/s, v_r/c_s +1.059e-01 / +1.075e-01, rho rel diff +3.44e-03, T +6.50e-04, E_rad +2.60e-03
  - below r 3.46220e+12: v_theta +7.533e+00 / +1.581e+01 cm/s, v_phi +6.776e-03 / +4.696e-02 cm/s, v_r/c_s +1.054e-01 / +1.070e-01, rho rel diff +3.28e-03, T +6.41e-04, E_rad +2.57e-03
  - below r 3.47307e+12: v_theta +6.935e+00 / +1.496e+01 cm/s, v_phi -2.308e-02 / -1.388e-01 cm/s, v_r/c_s +1.056e-01 / +1.071e-01, rho rel diff +3.04e-03, T +6.38e-04, E_rad +2.55e-03
  - above r 3.48394e+12: v_theta +6.361e+00 / +1.423e+01 cm/s, v_phi -2.263e-02 / +4.687e-02 cm/s, v_r/c_s +1.060e-01 / +1.074e-01, rho rel diff +2.94e-03, T +6.40e-04, E_rad +2.56e-03
  - above r 3.49481e+12: v_theta +6.113e+00 / +1.378e+01 cm/s, v_phi +1.450e-01 / +2.171e-01 cm/s, v_r/c_s +1.081e-01 / +1.093e-01, rho rel diff +2.43e-03, T +6.58e-04, E_rad +2.64e-03
  - above r 3.50568e+12: v_theta +6.057e+00 / +1.298e+01 cm/s, v_phi +9.946e-02 / +1.467e-01 cm/s, v_r/c_s +1.143e-01 / +1.154e-01, rho rel diff +2.10e-03, T +7.07e-04, E_rad +2.83e-03
- **Bulk values, from user.hst at matched time:**
  - L_top: u 4.1482e37, l 4.1469e37 (-3e-4).
  - KE_int: u 1.831e40, l 2.634e40 (+44 %).
  - KE_lat = KE_int - KEr_int: u 1.65e39, l 4.04e39 (2.4x).
- **Shell-mean v_theta in the 3 shells around each interface:**
  - Inner interface (2.435e12): u about -20 cm/s, l about -64..-72 cm/s.
  - Outer interface (3.4785e12): u +6..+8 cm/s, l +13..+17 cm/s.
  - In both arms v_theta is smooth across the interfaces, with no jump at the interface cell.
  - l's |v_theta| is 2-3.5x u's at both interfaces; this follows its larger KE_lat.
- **Shell-mean v_phi:** below 1 cm/s in both arms.
- **Over all 256 shells (matched time), l vs u:** max |rel diff| rho 6.6e-2, T 5.0e-3, E_rad 2.0e-2; max |v_r/c_s (l - u)| 0.11 (max |v_r/c_s| 8.6).
- (At equal cycle 2000, i.e. at 2x the model time in l, the shell means differ much more, by up to 7x in rho. That comparison is not meaningful, so it is not shown.)

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)

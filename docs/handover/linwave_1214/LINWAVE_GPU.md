# LINWAVE_GPU: sp + cs linear radiation-acoustic waves for the Caltech H200 (2026-12-14)

Source: branch prov, sha **574c7a023** (code identical to 0fd9854a2; adds the scripts).
Tarball: /orion/ptmp/jinma/clean_1115/stag2/linwave/src_574c7a023.tgz (md5 ac42708af740).
Build: the standard CUDA recipe, built-in pgen (no -D PROBLEM). Single rank, 1 GPU per run.

Files (in the tarball, docs/handover/scripts/linwave/):
- decks/wave_cs.athinput: cubed sphere, sectoral l = 8 about z (4 panel seams), shell
  r 1.3255-1.3755, 4 radial cells, nx2 = nx3 = 2 x (cells per wavelength) per panel, one
  MeshBlock per panel, reflecting r walls; IC = pgen equilibrium-diffusion mode.
- decks/wave_sp.athinput: spherical polar, m = 16 phi wave on the full 2 pi ring, shell
  r 2.4965-2.5965 (lambda = 1), theta 1.4708-1.6708 periodic (vet_gd_theta_wall = periodic),
  4 x 8 cells across, ONE MeshBlock laterally (needed: the band takes 17 cells, raw global band).
- gpu_cmds.txt: 65 command lines, one per case and rung (lines 1-35 sp, 36-65 cs). Set
  ATHENA = the binary, DECKS = the decks directory, OUT = an output root, then run each line
  (they are independent). Cases: tau 1e-3 / 1e7 x Prad/Pgas 1e-3 / 1e3 and tau 1 Prad/Pgas 1,
  C = c/a 1e3. Rungs: s16/s32/s64 (sp) or s16/s32 (cs) = cells per wavelength at a fixed dt
  (space ladder); t0..t3 = 16 cells per wavelength, dt halved 3 times (time ladder). Tight
  solver tolerances (newton_conv_max 1e-13, newton_tol 1e-14, solver_tol 1e-13), amp 1e-6.
  Outputs: bin dumps (vet, hydro_w) at t = 0 and tlim, plus every tlim/8 on the s32/s64 rungs.
  Each rung writes run.log in its directory; a rung is done when the log has the final
  cycle line and no FATAL.
- Analysis (needs numpy + the repo's tests/vet_clean/vett.py beside the scripts, as in the
  tarball layout: copy vett.py next to lwgeo.py): `python3 lwgeo.py $OUT` (reads cases.json;
  directories $OUT/sp_<case>/<rung>, $OUT/cs_<case>/<rung>). It prints per case the omega fit
  vs the analytic root, the space errors and orders (sp: against the exact eigenmode; cs:
  16 vs 32 self-difference) and the time orders (successive differences).

CPU reference (keep running until the GPU results arrive): obs 630182 (cs, 30 jobs) and
630772 (sp, 35 jobs, one-MeshBlock sp deck), output /carnegie/nobackup/users/jma/athk/linwave/geo_v2.
CPU cost: cs ~0.8-2 s/step at 16 threads (s16 rung 1024 steps 400 s; s32 ~8x cells);
sp ~1.4 s/step at 8 threads (s16). First CPU results (cs, tau 1e7 corners, t0-t2): time
orders rho 1.99, T/E 2.02 (Prad/Pgas 1e-3) and rho 1.99, T/E 1.94 (Prad/Pgas 1e3).

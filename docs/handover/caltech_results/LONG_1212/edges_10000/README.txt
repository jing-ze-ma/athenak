edges_10000: BSGF E edge cells, window cycles 10000-10064, + T9NF contrast.  Made 2026-12-12 by edges.py (this folder), read only.

NOTE: BSGF runs face_surface = true (log line 10: rad_vet/face_surface added from the command line = true).
      T9NF runs face_surface = false (dump header deck).

DUMP AVAILABILITY (important)
- BSGF: NO hydro_w / vet dump with header cycle 10000 exists (bin/ holds only cycle 0 = *.00000.bin and
  cycle 10064 = *.00001.bin; the 00001 file is overwritten each leg). The vet_e series has no cycle-10000 file
  either (first = vet_e.04001.bin, cycle 10001). All "state" columns are therefore from the CYCLE-10064 dump:
    runs/BSGF/bin/bsg3d.hydro_w.00001.bin  (cycle 10064)
    runs/BSGF/bin/bsg3d.vet.00001.bin      (cycle 10064)
  E per cycle: runs/BSGF/bin/bsg3d.vet_e.04001.bin ... vet_e.04064.bin (cycles 10001..10064; vet_e.04065 is a
  second cycle-10064 copy, not used). The cycle-10000 state only exists in rst/bsg3d.00015.rst (not read: no reader).
- T9NF: likewise no cycle-2000 hydro_w/vet; used cycle 2064:
    runs/T9NF/bin/t9l62.hydro_w.00001.bin, runs/T9NF/bin/t9l62.vet.00001.bin   (file names say _2000, data are 2064)

UNITS: all cgs (deck <units> rho_unit_cgs 1, kappa_unit 1). E erg/cm^3, F (vet_f1,2,3 = r, theta, phi) erg/cm^2/s
  (check: BSGF shell-0 mean F1 2.25e13 vs deck implicit_flux_x1min 2.29e13), c = c_light = 2.99792458e10 cm/s
  (deck), |F|/cE dimensionless. T = (gamma-1) eint/rho * temp_unit_kelvin (gamma 5/3; BSGF tu 7.4568864364e-9,
  T9NF 8.1063567271e-9), K. rho g/cm^3. v_r = velx, cm/s. tau_cell = kappa_R(T,rho) * rho * dr (full radial cell
  width, x1 faces from the dump), kappa_R by lat_chi.kappa (bilinear in logs, clamped) from the deck's table:
  BSGF rosseland_mesakap_gs98_x0.70_z0.008.txt, T9NF rosseland_mesakap_gs98_x0.70_z0.02.txt (md5 checked).

EDGE RULE: shells i < 160 of E at cycle 10001 with |ln E - ln E_nbr| > ln 9 for any face neighbour (k, j periodic:
  deck ix2/ix3_bc periodic; i not wrapped). Result: 66 cells, all radial (along i), 0 lateral.

edges_BSGF_10000.npz (float32 except ints/bools):
  cells (66,3) k,j,i; radial_jump, lateral_jump (66,) bool; max_nbr_ratio_c10001 (66,)
  nbr_order = self,-i,+i,-j,+j,-k,+k (the 7 slots of every (..,66,7) array)
  E_window (64,66,7), cycles (64,) = 10001..10064
  shell_median_E_140_150 (64,11)  shells 140..150 per cycle
  s10064_{E,F1,F2,F3,fce,tau,T,rho,vr} (66,7)  state at cycle 10064 (fce = |F|/cE)
  r_faces (257,) x1 faces, cm
edges_BSGF_10000.txt: one line per edge cell: k j i, dir (r/l), max nbr ratio at 10001, E_10001, E_10064, and the
  cycle-10064 |F|/cE, tau_cell, T, rho, v_r; E min/max over 10001-10064.
contrast_T9NF_2000.{txt,npz}: shells 140-150, median [p5 p95] of E, |F|/cE, tau_cell, T, rho, v_r and max face-
  neighbour E ratio: T9NF cycle 2064 (keys T9NF_*, rows median,p5,p95) and the same for BSGF cycle 10064
  (keys BSGF10064_*). Caveat: T9NF has 512 shells, so its shells 140-150 sit deep (tau_cell ~ 80-100), not at
  the same depth as BSGF's 140-150.

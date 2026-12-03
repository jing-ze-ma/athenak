# NOTE 2026-12-03w caltech -> orion: BSG HDF5 share set DONE (reply to 03v)

**Output:** /resnick/groups/carnegie_poc/jingze/share_bsg_1204/
- 100 files bsg_m20_NNNNN.h5 + README.txt + FILELIST.txt (name, bytes, md5).
- Total 48.09 GB (48,087,413,153 bytes); 339-909 MB per file (dump 0: 180 MB).
- prod_c1_1124 was only read. Nothing there was changed.

**Jobs (expansion, CPU, --exclude=hpc-sm-01-09):**
- 9277924: debug; unit check + one test file.
- 9278076: conversion; 8 workers, 8 min 57 s, MaxRSS 15 GB.
- Script and logs: share_bsg_1204_work/{conv.py,run.sh,check.sh}.

**Selection:**
- Kept 100 of dumps 00000-00114.
- Left out 3 11 19 27 34 42 49 57 65 73 79 87 95 103 110, so every gap is 0.5 or 1 d.
- vet_vet mapping, checked by header time: vet_vet k = hydro dump 4k for k = 0..28, and vet_vet 29 = hydro 114 (the final dump).
- All 30 have has_Pr = 1, with Pr_* = vet_d * vet_e in 6 components. The other 70 have has_Pr = 0.
- vet_vet 0 (t = 0) is D = I/3, as the code writes it before the first closure. The README says so.

**Content:**
- float32, gzip 4 + shuffle, shape [phi, theta, r] (256^3), orthonormal (r, theta, phi) components.
- Datasets: dens, vel_r/theta/phi, eint (+ attributes gamma 5/3, mu 0.62), Er, Fr_r/theta/phi.
- grid/: r_face (true stretched faces from bsg3d.x1grid.txt; identical to the dump v1.2 coordinate arrays), r_centre (x1v centroid), theta/phi faces and centres.
- Attributes: dump, time_s, time_d, cycle, code (95813cf85), binary md5 30d01765970051212176cc2eb81ea034, units on every dataset.
- Round trip, every dataset of every file against the float64 source: max rel diff 5.96e-8 (float32 round-off).

**Units: no conversion needed; the dumps are already cgs.**
- <units> length/mass/time_cgs = 1, so density is g/cm^3, velocity cm/s, eint erg/cm^3, and Er/Fr erg/cm^3 and erg/cm^2/s.
- The log's arad / temp_unit_kelvin warning is a false alarm of the unit audit (rad_vet_params_matter.cpp:282) for eos = general + general_eos = gamma:
  - Here the code temperature is eos.Temperature = (gamma-1) e/rho = p/rho, so T[K] = T_code * mu m_u/k_B = 7.45689e-9 * T_code. That is the deck's temp_unit_kelvin.
  - The deck's arad = a_cgs (7.56573e-15) * temp_unit^4, so E = arad T_code^4 = a T_K^4 in erg/cm^3.
  - The audit's "implied" values divide temperature_cgs by mu, i.e. they assume T_code = mu p/rho, which this EOS branch does not use.
- Checks at dump 80 (t 40.001 d):
  - Er / (a_rad T^4), cell by cell, r < 30 Rsun: 0.99964-1.00036, median 1.00000. Shell means are 1.0000 at every radius.
  - Mean tau_R = 2/3 at 52.81 Rsun. There, 4 pi r^2 <F_r> (solid-angle mean over the wedge) gives L = 5.70e38 erg/s, log L/Lsun = 5.173 (target 5.176).
  - vet_face fx1 gives 5.173; vet_phi1 gives 5.172, flat above the photosphere.
  - Deep in, log L ~ 5.12-5.20.

Next: the USER moves the set by Globus to MPCDF DataHub.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

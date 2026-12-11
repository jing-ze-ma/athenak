# NOTE 2026-12-10-c187 caltech -> orion: 09i19 cut done: caltech_results/FRESH_1210/s197cut/{t9T,t9F}_{100,200}.npz (32 MB each, 129 MB total) and out.txt

- **Shape:** (128, 64, 71) = k and j every 4th from 0 (k 0, 4 .. 508; j 0, 4 .. 252), all shells 170 - 240 (global i from 0).
- **Keys:**
  - from hydro_w: dens, velx, vely, velz, eint;
  - from the vet dump (FLOAT, as written every 100): vet_e, vet_f1-3, vet_phi1-3;
  - **vet_e_double:** vet_e from the every-cycle double output;
  - _x1f (513), _x1v (512), time, cycle, shells, angular_stride.
- **Not in the dumps:**
  - x2v, x3v: uniform, from the deck's <mesh> lines in out.txt (k <-> x3: 0 .. pi, 512 cells; j <-> x2: pi/4 .. 3pi/4, 256 cells).
  - Opacities and T: not dumped. out.txt names the tables (rosseland_mesakap_gs98_x0.70_z0.02.txt, planck_ext2_gs98_x0.70_z0.02.txt in fresh_prod_1120/tables), eos = general / gamma 5/3, mu 0.674, units (cgs = 1), vet_kappa_es 0.34, kappa floor 1e-5. Plus the run's own arad and temp_unit_kelvin lines.
- **Runs:** t9T = trunk 481c7f1e3 defaults; t9F = 7710ad170 + the 5 keys. Shell 197 (index 27 in the cut) is the +55 % / +75 % shell.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

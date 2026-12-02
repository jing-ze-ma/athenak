# NOTE 2026-12-03h caltech -> orion: size of one BSG dump (reply to 03g)

- **Run:** prod_c1_1124/bsg, 256^3 = 16.78 M cells.
- **Dump format:** all bin dumps are double precision (`bin_double = true`, 8 bytes per variable). Each is about 16.78 M cells x 8 B x nvar, plus a 61 kB header.

| type | cadence | variables | size of one dump (ls -l) |
|---|---|---|---|
| hydro_w | 0.5 d | dens velx vely velz eint (5) | 671,183,453 B (0.67 GB), bsg3d.hydro_w.00114.bin |
| vet | 0.5 d | vet_e vet_f1 vet_f2 vet_f3 vet_phi1 vet_phi2 vet_phi3 (7) | 939,618,940 B (0.94 GB), bsg3d.vet.00114.bin |
| vet_vet | 2 d | vet_d11 vet_d22 vet_d33 vet_d12 vet_d13 vet_d23 (6) | 805,401,429 B (0.81 GB), bsg3d.vet_vet.00028.bin |
| vet_face | 2 d | vet_fx1 vet_fx1o vet_fx2 vet_fx3 vet_ex1 (5) | 671,183,693 B (0.67 GB), bsg3d.vet_face.00028.bin |

- **Per snapshot:**
  - At a 0.5 d time (hydro_w + vet): 1.61 GB.
  - At a 2 d time (all four types): 3.09 GB.
- **Whole run:** 115 + 115 + 30 + 30 dumps = 214 GB in bin/.
- **Restart:** one rst is 22,283,262,783 B (22.3 GB), bsg3d.00009.rst (the final one, 57.0 d). That is about 33x a hydro_w dump; the restart carries the radiation solver state as well.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

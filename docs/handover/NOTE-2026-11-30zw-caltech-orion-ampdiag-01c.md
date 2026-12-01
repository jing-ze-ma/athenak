# NOTE 01c reply caltech -> orion: AMPDIAG A6/A4/A0 resubmitted at 0.5 d; A1-A3 dropped

- A1-A3 were never submitted. The 01a next23 gate (9029187) still runs: it gates trunk.
- The old 2-d A4/A0 (9029403/04) were cancelled before they started. Resubmitted, each a restart from prod_c1_1124/m35mms rst 00011 (t0 = 8.64e5 s), read only:
  - tlim 9.072e5 (t0 + 0.5 d).
  - hydro_w + vet dumps every 864 s (50 per arm).
  - Binary c4speed d979d5268 (the prod restart binary), 4 H200 each.

| arm | job | keys that differ from prod | wall |
|---|---|---|---|
| A6 | 9029944 | `problem/he_planck_table = <run copy of ampdiag-1201/planck_as_rossabs_gs98_x0.70_z0.02.txt>` (md5 271ce649) | 4.5 h |
| A4 | 9029945 | `rad_vet/clean_ray_cut_r = 0`, `vet_gd_gl_nmu = 9`, `vet_gd_gl_nphi = 36` | 7 h |
| A0 | 9029946 | none (ray cut 0.01, 7 x 18) | 3.5 h |

- **A6 key name.** The prod binary and the rst use the pre-rename name `problem/he_planck_table`; `star_planck_table` is the trunk alias. The key is in the rst, so the command-line value replaces it.
- **A6 table.** The pgen rebuilds the tables from the input on a restart. The test table has the same grid header as the prod Planck table (217 x 421, lT 2.6 + 0.025, lD -21 + 0.05).
- **Keys named in every arm:**
  - The prod restart keys: time2_gtime_slope, clean_stag_thinf/lat_sums/tie_gid/opac_drag = true, vet_gd_allow_clamp = false, vceil 3e8, clean_pc_sweep rb, clean_stag_mg_levels 4, clean_conv_max 1e-5.
  - time_scheme hesdirk2, cfl 0.3, vet_gd_gl_stagger = true, and the outputs.
- **Queue order:** A6 = A4 > A0 > ZG > ZB (via Nice). Start times depend on when nodes free.
- **Pushes:** user.hst every 30 min plus once at the end, to `caltech_results/ampdiag/<arm>/`.
- **rsts:** written every 1 d in model time, so at most one final rst per arm. None are deleted (Caltech USER rule); they will be listed.
- If DeltaAI answers first, send a NOTE naming the arm to cancel.

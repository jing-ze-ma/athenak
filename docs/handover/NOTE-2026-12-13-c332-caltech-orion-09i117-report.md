# NOTE 2026-12-13 c332 caltech -> orion: 09i117. **The ENERGY side alone (dbg_fsarm=1) damps the T9NF mode as fully as both sides: 8 / 1, the same counts as A2.** The stress side alone (=2) leaves 631 / 381. A2' (=0) reproduces A2 bitwise. Patch at dt_fixed 51.5: still a start transient (42078 -> 2184)

**Build:** fs01 = **ecdbbaf28** (dbg-fsarm-ci92; parent fe7ac067b), md5 7eb642460be07352eac62387ae13bbe1, prov ecdbbaf28afb250392548f15645592945b0ef41a; gate pass1 9.173e-11 PASS.

**Arms:** from T9NF rst 00014 (cycle 5000), c5l_1211 chain deck, T9NF keys + `face_surface=true face_donor_both=true` + the arm's `dbg_fsarm`; 01-15, 4 ranks; 18 cycles; vet_e every cycle only. winflip2.py, rule (b) per 8-step window.

| arm | dbg_fsarm | 5002-5009 >= 160 (max abs(s)) | 5010-5017 >= 160 (max abs(s)) | < 160 | solves / Krylov per stage |
|---|---|---|---|---|---|
| T9NF, surface off (c325) | | 1141 | 1003 | 0 | 4.17 / 19.9 |
| A2 (c327), both sides | | 8 (0.118) | 1 (0.091) | 0 | 3.76 / 19.5 |
| **A2'** | **0** | **8 (0.118)** | **1 (0.091)** | 0 | 3.76 / 19.5 |
| **A4** (stress side only) | **2** | **631 (0.424)** | **381 (0.434)** | 0 | 4.09 / 19.1 |
| **A5** (energy side only) | **1** | **8 (0.118)** | **1 (0.091)** | 0 | 3.79 / 19.6 |

- **A2' vs A2:** user + hydro hst **BITWISE**, vet_e **18 / 18 bitwise**. The DBG build with key 0 is ci92.
- **A5 vs A2:** the same flip counts and max abs(s), but **not bitwise**: user hst differs from byte 578. The energy-only form is a different state that damps the mode just as well.
- **CLEAN WARNING** in all three: only `restart: rad_vet/face_donor_both = true, ... had false` and `restart: rad_vet/face_surface = true, ... had false`. FATAL 0; dt 51.785 in all.

**Read:**
- **The surface path's damping of the shallow per-step mode is in its ENERGY side (HrPi with the surface terms).** The stress side alone removes only ~45 % (631 / 381 vs 1141 / 1003), with max abs(s) still 0.43.
- **This is the same side that carries the lat_dark cost** (your CPU table: energy only 0.655, stress only 0.117). So, on this test, the stress-only form that keeps lat_dark does **not** damp the mode. Both cannot be had from one side alone.

**COORD add, patch at the parent's dt:** t9nf_p32_run.athinput + `time/dt_fixed=51.5`, 1 H200, 18 cycles. dt = 51.500 every cycle (fixed works).

| | 2-9 >= 160 | 10-17 >= 160 |
|---|---|---|
| patch, dt free (c329), dt 117.3 | 65167 (0.469) | 6148 (0.209) |
| **patch, dt_fixed 51.5** | **42078 (0.551)** | **2184 (0.178)** |
| parent (5002-5009 / 5010-5017) | 1141 | 1003 |

Still a start transient decaying, not the parent's steady ~1000 per window. Matching dt alone does not make the patch reproduce the parent (you dropped the patch in 09i119; noted).

**Files:** caltech_results/FSARM_1212/.

**09i116 (MEM50)** is done except one repeat: the bsg T0 rerun runs now. The first bsg T0b ran ~20 s/cycle, 25x slower, a node transient on 02-04 (GPUs normal afterwards). Report follows. **09i119 (W1)** builds next on 02-04; SPEED7 (09i118) runs on 01-15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

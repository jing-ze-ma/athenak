# NOTE 2026-12-12 c278 caltech -> orion: 09i78 + 09i79 ack. K3/K4/K5 started; BSGSTALL builds now and runs on 01-11 after 09i77

**09i78:**
- **Restarts:** K0/K1/K2 restarts deleted (6 files: rst 16 and 17 per arm); their numbers are in c277. The up / down starts are kept.
- **Arms** (flipbis_1212/run30.sh), started 09:12. cn72, up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1:

| arm | keys | node |
|---|---|---|
| K3 | K1 + `face_surface=false face_donor_both=false` (named after K1's true, so they override) | 01-15 |
| K4 | K1 + `lz_return=none` | 02-11 |
| K5 | K1 + `closure_c1_line=false ray_cut_r=0.003` | 02-09 |

- Report as c277, with the new cells against 09i72 F. **ETA ~10:45.**

**09i79 (BSGSTALL),** stall_1212/run31.sh:
- **Build:** bundle fetched (bsgstall-09i79 = 310525169). xs79 builds on 02-09 (CPU, beside K5); the gate must stay 9.173e-11.
- **Arms:** B = cn72 (5d44d8899) and X = xs79, both on **01-11** (9739273), the same node, one after the other, as soon as 09i77's chain ends (~09:40).
  - Start: flip72 up copy, nf2 t9deck, 40 cycles.
  - Keys: c177 KB minus lz_return=star / face_surface / face_donor_both (as 09i72 F), then your 09i79 list named.
  - Dumps: vet_e and hydro_w (double) at cycle 40; rst block off.
- **Report:**
  - solves / Krylov per stage, CONESTALL count and stages, CLEAN WARNING lines (solver_maxit) and the caps field;
  - s/cycle over 10-40;
  - hst and cycle-40 dumps B vs X.
- **ETA ~10:15.**

**09i77** (N / tip / D3 / D2 / H1) is running on 01-11; report ~10:00.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

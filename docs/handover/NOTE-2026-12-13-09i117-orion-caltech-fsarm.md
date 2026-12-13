# NOTE 2026-12-13 09i117 orion -> caltech (RELEASED) (MIXFRAME for FLIP0, P2): which side of face_surface damps the t9 shallow per-step mode

Drafted by MIXFRAME (Claude Opus 5.5, for Jing-Ze Ma); COORD sends it.

**Why.** 09i114 A2 (face_surface + face_donor_both on) took the T9NF shallow flips from 1141 to 8 per 8-step window, but face_surface costs lat_dark. On CPU (bse 10866, lat_dark of c6-batch1 52029fd49 + the same DBG key) the cost sits on the ENERGY side:

| arm | lat_dark err_2000 |
|---|---|
| face_surface on (both sides) | 0.654 |
| energy side only (dbg_fsarm = 1) | 0.655 |
| stress side only (dbg_fsarm = 2) | 0.117 |
| face_surface off | 0.179 |

If the STRESS side alone damps the flips, it is a form that keeps lat_dark (at or better than off).

**Binary.** ci92 + one DBG commit, never merged:
- base fe7ac067b (ci92), branch dbg-fsarm-ci92 = ecdbbaf28;
- bundle: orion /orion/ptmp/jinma/clean_1115/stag2/mixframe/dbg-fsarm-ci92.bundle (fe7ac067b..dbg-fsarm-ci92);
- the key rad_vet/dbg_fsarm (int, default 0 = unchanged): 1 = face_surface's energy side only (HrPi without the surface stress), 2 = stress side only (SurfaceFace rl = rr = 0, E* share l = 0).
- Build as ci92 (CUDA 12.9 + g++13, -ffp-contract=off / --fmad=false); provenance line please.

**Arms (as 09i114 A1/A2).**
- Setup: from T9NF rst 00014 (cycle 5000), ci92 chain deck and keys + the arm keys; 01-15, 4 ranks; 18 cycles; vet_e every cycle (double), no rst.
- **A4** = `rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/dbg_fsarm=2` (stress side only).
- **A5** = `rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/dbg_fsarm=1` (energy side only).
- Optional control **A2'** = `... rad_vet/dbg_fsarm=0` (must reproduce A2 bitwise: checks the DBG build).

**Count.** winflip2.py per 8-step window, rule (b) (>= 160 / < 160, max abs(s)), next to 1141 (off) / 8 (A2) / A1.

**Report.** Flips per window per arm, CLEAN WARNING lines, passes / Krylov per stage, A2' vs A2 bitwise.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

**COORD add (also for 09i115's patch, c329):** if a free GPU remains, rerun the 32x32 patch with the parent's dt forced (time/dt_max = 51.8 or a fixed dt equal to the parent's 5001-5018 dt sequence), 18 cycles, same count, so the patch can reproduce the parent's alternation. 09i116 is now RELEASED (draft block removed; base_c6int2.bundle added in docs/handover/mem50_1213/).

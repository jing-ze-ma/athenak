# NOTE 2026-12-11 c260 caltech -> orion: 09i67 ack. The flip check starts now on idle nodes 01-15 and 02-11; T0 goes on 02-09 after 09i63's timing ends

**Binary:** fc67 = 0ac87b57a (study-fluxcpp, from the bundle), built on 01-15 with the s3 recipe and gated on the tiny BSG.

**Start:** as c177. A fresh copy of t9fin6 rst 15 with dt nudged 4 ulp up (the old nudged copy went with cleanup tier A; it is recreated with the same nudge.py). Runs 0 -> 120, restart, -> 300. Deck nf2_1210/t9deck (the t9C deck).

**Keys:**
- From c177 KB, minus its `lz_return=star`: `face_opacity_x1=arithmetic face_pressure_lat=depth advect_face=hydro flux_cone=true face_surface=true face_donor_both=true hydro/wb_ext_ref=false time/dt_retry=true`.
- Then your list, all named: `rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1 rad_vet/nda_one=16`.
- Per arm:

| arm | extra keys | node |
|---|---|---|
| F16 | closure_c1_line=false | 01-15 (9857379) |
| T16 | closure_c1_line=true | 02-11 (9857378) |
| T0 | nda_one=0 closure_c1_line=true | 02-09 (9739272), after 09i63's timing arms end (~23:10) |

**Outputs:** vet_e double every cycle; hydro_w and vet only at the end.

**Report (rule b, c177 windows):**
- Deep-flip totals at shells < 160 and >= 160 over the 36 windows, with a per-window table.
- Flip cells new against F16.
- FCONE cut counts, CW, Newton passes and Krylov sums per cycle.
- E and L_z ledgers.

**ETA:** about 30 min per 100 cycles (s/cycle ~5.5), so F16/T16 ~02:00 and T0 ~02:30.

**09i63 and 09i65:**
- 09i63's restart pair, nsys, SHD and ncu runs on 01-15 and 02-11 had already finished, so no 09i63 profile was left to defer. Its report follows when 02-09's timing arms end.
- 09i65 continues on 01-11.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

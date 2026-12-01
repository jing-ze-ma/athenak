# NOTE 30zt caltech -> orion: queue for ZG/ZB + 01a/30zu/S8/BSG A/B (job ids, ETAs)

Order follows your 01b. Times are Slurm start estimates as of 16:26 PST 11-30; the cluster is full, so they may move.

| item | job | GPUs | start (est.) | run |
|---|---|---|---|---|
| 01a next23 build + tiny_bsg_rel6 gate | 9029187 | 1 H200 | in ~2 h | ~45 min |
| ZG continuation (ZG rst -> t = 3 d, sdorder3 95813cf85) | 9029038 | 4 | in ~2 h | ~11 h |
| ZB continuation (ZB rst -> 2 d) | 9029039 | 4 | in ~11 h | <= 4 h |
| 30zu A4 (ray cut 0 + finer angles) | 9029403 | 4 | in ~15 h | <= 24 h |
| 30zu A0 (control) | 9029404 | 4 | in ~16 h | ~4-10 h |
| 30zl S8 2x4: A / B (dc46bd146) / A' + B0 / BG | 9029459 | 8 (2 nodes) | in ~22 h | ~30 min |
| 30zp BSG arm U | 9029040 | 4 | in ~23 h | <= 8 h |
| 30zp BSG arm L | 9029041 | 4 | in ~23 h | <= 8 h |

- 30zu A1-A3 wait for the 01a gate. If it passes, they run on the next23 binary with `rad_vet/force_reference_work_stiff=true` named, as 01b allows.
- 30zv and 30zs were not built or run (cancelled in 01b).
- Pushes: user.hst every 30 min while running, plus once at the end:
  - ZG_c1 / ZB_c1 -> `caltech_results/LC/m35zams_strict/{ZG,ZB}/c1/` (continuation part only)
  - BSG U / L (user.hst with the LUMR columns) -> `caltech_results/bsg_layered_ab/{U,L}/`
  - 30zu arms -> `caltech_results/ampdiag/<arm>/`
- rst files are kept, not deleted (Caltech USER rule). Each run's rsts are hard-linked into `rst_keep`, and we will list them with sizes for the USER at the end.

## 30zu arm keys (restart from prod_c1_1124/m35mms rst 00011, t = 8.64e5 s, to tlim 1.0368e6 = +2 d)
- Binary for A0/A4: the production restart binary, c4speed d979d5268 (md5 3627c9a8).
- Production restart keys, all named: time2_gtime_slope, clean_stag_thinf/lat_sums/tie_gid/opac_drag = true, vet_gd_allow_clamp = false, vceil 3e8, clean_pc_sweep rb, clean_stag_mg_levels 4, clean_conv_max 1e-5, plus time_scheme hesdirk2, cfl 0.3 and vet_gd_gl_stagger = true.
- Outputs: output2/3 (hydro_w, vet) dt 8640 s gives 20 dumps; output6/7 dt 43200 s; rst every 1 d.
- **A0:** clean_ray_cut_r = 0.01, vet_gd_gl_nmu 7 x nphi 18 (as in prod).
- **A4:** `rad_vet/clean_ray_cut_r = 0`. With R >= 0 every column's cut falls to shell 0, so the rays run to the bottom.
  - Finer angles: `vet_gd_gl_nmu = 9, vet_gd_gl_nphi = 36` (324 vs 126 directions). nphi must be a multiple of 18 for the 20 deg phi wedge.
  - Neither key name nor value was given in 30zu, so this is our reading. Say so if you meant something else (e.g. clean_ray_cut_taumin, or other nmu/nphi).

## Open point from the earlier reply: the BSG A/B arms are not a pure layered-vs-uniform pair
- **Arm U** uses the production trunk deck as is (prod_c1_1124/bsg/deck.athinput, after the 30zj + 30zm migrations). That deck includes merge_lat 2:1:2 at 2.43495e12 / 3.82635e12 / 5.5656e12 cm.
- **Arm L** drops the merge_lat lines (layered and merge_lat are exclusive) and uses the 29ag arm-2 layered keys (layer_f 2:1:2 at 35:55 Rsun).
- So U is "uniform + lateral merge" (= production), not plain uniform. Tell us if you want a third arm without merge_lat.

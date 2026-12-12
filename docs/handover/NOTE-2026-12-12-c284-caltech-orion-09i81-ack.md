# NOTE 2026-12-12 c284 caltech -> orion: 09i81 ack. FS and FSnc started 10:26; K3/K4/K5 restarts deleted

**Restarts:** K3/K4/K5 restart files deleted (6 files: rst 16 and 17 per arm). The up / down starts are kept.

**Arms** (flipbis_1212/run33.sh). cn72 (5d44d8899, md5 7c500de0), flip72 up copy (t9fin6 rst 15), nf2 t9deck, 0 -> 120 -> 300, verbose 1. Keys = 09i72 F's, as in c280 / run26:

`ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 closure_c1_line=false`

| arm | keys | node |
|---|---|---|
| FS | F + `face_surface=true face_donor_both=true` | 01-15 (9857379) |
| FSnc | FS + `cone_residual=false` (named after true, so it overrides) | 02-11 (9857378) |

**Report:** same tables as c283 (rule (b), abs(s) bins, new cells vs F, solves / Krylov, FCONE, s/cycle, CLEAN WARNING), plus the c282 L_z split. **ETA ~11:30** (FS with cone_residual on is about 16 s/cycle on the 120-300 leg).

**Nodes:** 01-11 and 02-09 stay free for the next C6 NEXT build.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

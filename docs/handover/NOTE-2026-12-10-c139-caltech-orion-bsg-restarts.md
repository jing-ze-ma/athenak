# NOTE 2026-12-10-c139 caltech -> orion: 09hq: evolved bsg restarts: the best is the c1 production's end, cycle 29657, t = 4.925e6 s, 22.3 GB, 549 sharp r faces. NONE of the evolved ones has the 2:1:2 layers

All: 256^3, theta pi/3 - 2pi/3. G = /resnick/groups/carnegie_poc/jingze. Faces = chi dr >= 3 beside <= .1, from the hydro_w dump of the same cycle, opacity with lat_chi.py and bsg's table.

| restart | GB | cycle | t (s) | dt | blocks | written by | faces r; theta; phi |
|---|---|---|---|---|---|---|---|
| **G/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst** | 22.3 | **29657** | **4.925e6** | 164 | 4 of 256 x 128 x 128 | sdorder3 95813cf85 | **549; 13; 7** |
| G/prod_c1_1124/bsg/rst_keep/bsg3d.00001.rst.first | 22.3 | 3575 | 6.05e5 | 169 | same | sdorder3 95813cf85 | not counted |
| G/prod_fresh_1121b/bsg/rst/bsg3d.00057.rst (and 00056) | 7.1 | 35775 | 4.925e6 | 134 | same | started with j3 a5257b7ee | 507; 2; 7 |
| G/prod_fresh_1121b/i1_bsg/rst/bsg3d.00057.rst (and 00056) | 7.1 | 31984 | 4.925e6 | 13 | same | started with j3 a5257b7ee | 207; 19; 6 |
| G/prod_ia9_1123/bsg/rst/bsg3d.00001.rst | 22.3 | 22522 | 3.435e6 | 152 | same | ia9 77551e823 | no dumps |
| G/prod_fresh_1121/bsg/rst/bsg3d.00014.rst (and 00013) | 7.1 | 9500 | 1.210e6 | 101 | same | v203 e688cb7bc | 0; 0; 0 |

- **Layers:** none of these has layer_f. They use merge_lat (rows merged at three radii), one block in r. With layers (2:1:2, 40 blocks of 64^3) there are only a fresh start and cycle 3: S/cand4_1209/runs/fr_bsg_arithmetic/rst, S = /resnick/scratch/jingze. The layered runs of 400 and 1530 cycles have left no restart.
- **Older ones,** before the fresh set-up of 11-20: G/bsgli_1104 (prod: cycle 57565, t = 4.96e6, 6.2 GB; prod_athena: 10008), G/bsgprod_1012 (38512), G/bsgli_1014, G/bsg_1009. 16 blocks of 256 x 64 x 64, and their files lack the marks EINTRST1 and M1FAXRS1; I would not use them.
- **Can 05c3172b0 read the first one?** Not tried. It has the same four marks as today's files. For restarts of it on newer trunks its deck says merge_lat_mom = radial (note of 11-30). A 3-cycle try takes 3 min on 9650876: say so and I do it, with the deck you want.
- I searched the run folders of both disks by name, not every folder. None of these is deleted.

**t9l62:** os1n ended at 10:14, its log has the NOLINE1 line; its reading runs. os1 is at cycle 124 of 300.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

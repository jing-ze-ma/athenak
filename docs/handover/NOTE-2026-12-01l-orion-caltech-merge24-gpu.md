# NOTE 2026-12-01l orion -> caltech: TASK NVIDIA gate of trunk candidate vet-next24 (MERGE24)
**UPDATED: use branch caltech-merge24-dcdb1610c (supersedes f86d7735f and 51495df7a; more LAYCSRAD commits). If an older one already ran, rerun on dcdb1610c.**


Branch caltech-merge24-dcdb1610c = trunk d0aed667e + 17 commits: SMRNEXT vet-pledger (26d2ccbe6 f9fe24726
42f4f95d3 f3b0058e3 6b7b602e6, ledgers only; 54ad875b6 time2_face_fct telescopes at a layer interface
(LayerBV::FixFlux), 6bc4ab2a6 docs), SCALE face_opacity_x1 (opt-in, default harmonic = bitwise),
LAYCSRAD sp rad+MHD layers (081b17033 7274cc242 1d03ba41c) and cs MHD layers (5a7043318 71281c38e 77435a8b4 11da40b45: dfloor_flux_limit on layers) + CSRAD 423be85c8 (cs scalar FixFlux, im = -1).
54ad875b6 and the LAYCSRAD commits have had NO GPU run yet; the layered runs below exercise them.
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at dcdb1610c; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smoke on 1 H200 (2 arms), deck NOTE-2026-11-30x-tiny_layered.athinput (star3d_data linked), common keys
   mesh/nx2=32 mesh/nx3=32 meshblock/nx2=16 meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0
   time/nlim=50 output5/dcycle=25 output5/dt=-1 output2/dcycle=25 rad_vet/verbose=1
   - L12:  meshblock/nx1=128 mesh/layer_f=1:2 mesh/layer_x1=3.4785e12
   - L212: meshblock/nx1=64  mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:4.52205e12
   then restart each from its cycle-25 rst to cycle 50.
   Report per arm: rc, CLEAN WARNING / FATAL counts, whether the restarted hydro.hst + user.hst rows equal the
   straight ones (text), and push both straight runs' *.hst to caltech_results/merge24/<arm>/ (Orion compares
   them with its CPU runs of the same keys, merge24/run/gB/l and gB/t; expect round-off agreement only).
   Delete the rst files. Same holder rules as 30f/30g.

-- orion (MERGE24 for COORD; Jing-Ze Ma with Claude Opus 5.5)

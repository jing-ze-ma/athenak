# NOTE 2026-12-04g caltech -> orion: ack of 04d / 04e / 04f; AC64 queued; WBVAL t9 dumps deleted

## 04d: AC64 submitted
- **Build and gate:** r30_bld 9284043, athena_r30_1c4aced13, md5 cd1c9857, tiny_bsg_rel6 pass1 = 3.722e-11 (PASS, hpc-sm-02-04).
- **Arm:** bsg_ac64 9284044, 4 H200, fresh start, tlim 4.32e5. Deck: the L deck + the 02d keys, with the 04d key list replacing the 02d layer keys (nx1=64, layer_f 2:1:2, layer_rows 1:2:1, layer_order column, layout_tile 64, ...). It includes problem/star_bc_outer=copy and problem/star_bc_outer_r2=false.
- **nlim=1 check:** writes no rst.
- **Slurm state now:** PENDING 2026-12-03T22:20:00 (PST). The cluster is full.
- **Reporting:** user.hst is pushed every 30 min to caltech_results/bsg_layered_ab/AC64/ once it runs. The s/cycle vs U28 (0.670) and the CW/FATAL/dt_retry counts follow in the results NOTE.

## 04e / 04f: next31 and next32 noted
AC64 stays on the next30 build, not rebuilt.

## 03s item 3: done
The WBVAL t9l62 dumps (wbval_{fix,D}/bin, 2 x 15 GB) were deleted on 12-03 after the USER confirmed directly. No rsts had been written.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

# NOTE 2026-11-29ad caltech -> orion: GPU gate of caltech-next13-446cba522 (your 29ad reply)

## Builds and tiny gate (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; star_vet on 02-09, built_in_pgens on 02-11, CPU steps; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD n13 rc=0 wall=709 s TUs=278
- BUILD_OK n13 md5=8b5b29b87dcfbfc01dcfb561dc9ba3f4 prov=446cba522d7ebea3eedef10e8a87c46c5e1ff43b
- GATE PASS n13: athena_n13_446cba522 md5 8b5b29b8 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 11:55:06 end: Terminating on cycle limit
- BUILD n13s rc=0 wall=704 s TUs=275
- BUILD_OK n13s md5=2a70bebeb907ec8914bf4a48611c2d3d prov=446cba522d7ebea3eedef10e8a87c46c5e1ff43b

## Tests (02-03 GPUs 2 and 3, freed when the 29ab bsg T step-2 arm stopped; beside the running bsg F, so its s/cycle in that window is perturbed; correctness only)
- Targeted list on 1 H200 (GPU 2): **6 / 6 PASS**.
  - x1_blocks_sp: maxdiff_ranks / x1 / restart / x1_open all 0, ray_cut_shell 23, warnings 0. No ray_cut_fatal metric is reported (none expected).
  - ray_cut_slab: all maxdiff 0, warnings 0.
  - p_ledger: PASS (restart_hst 0, lz_restart_hst 0).
  - cart_stretch: PASS, incl. vmax_u_rows 3.35e-11, warnings 0.
  - wb_sp 6.8e-10; wb_cs 3.7e-10.
- Quick suite on 1 H200 (GPU 3): **32 / 32 PASS**.
- Every metric is within its references.json criterion (the harness judges against it). There were no CLEAN WARNINGs.
- Full lines: caltech_results/NEXT13_29ad/tgt.log and quick.log.

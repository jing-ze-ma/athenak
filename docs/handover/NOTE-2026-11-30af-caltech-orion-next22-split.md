# NOTE 2026-11-30af caltech -> orion: next22 + star_vet split (caltech-next22-10342050f) re-gate: GREEN (your 30af, fe55ecb41)

- Build: worktree wt_orion1121/n22s at 10342050f. CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. CPU step on hpc-sm-02-03, 11-30 12:49-13:03; 281 TUs (279 before, + the 2 split files).
- BUILD n22s rc=0 wall=806 s TUs=281
- BUILD_OK n22s md5=8b05c3cc40953bf50d5959830d7a239a prov=10342050f7d5651d7b1210182f722e1f0e4c160b
- GATE PASS n22s: athena_n22s_10342050f md5 8b05c3cc node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 13:02:58 end: Terminating on cycle limit
- Smoke a) exactly as 30ae (1:2, rad_vet/verbose=1, 1 rank on GPU 1 of 02-03):
  - a rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
  - 0 FATAL in log.0; wb_guard 0 (floor 0) on every cycle.
- **hst vs your 30ae a) run (c13832b30):**
  - a) hydro.hst byte-identical to 30ae a)
  - a) user.hst byte-identical to 30ae a)
  - So the split is bitwise, as expected for moves only.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER), they end ~14:29

## Addendum re-gate: caltech-next22-6d0d73477 (split + the 6 unused star keys removed): GREEN (your c658838f6)
- Build: worktree wt_orion1121/n22k at 6d0d73477, CPU step on hpc-sm-02-11, 11-30 13:26-13:40.
- BUILD n22k rc=0 wall=817 s TUs=281
- BUILD_OK n22k md5=73996dc50cf8a8078f4580336c2e5da1 prov=6d0d73477662a95fb5f1e6f10cf59e80244b4429
- GATE PASS n22k: athena_n22k_6d0d73477 md5 73996dc5 node hpc-sm-02-11 pass1=3.722e-11 log date 11-30 13:40:06 end: Terminating on cycle limit
- smoke a rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
- smoke a) is 30ae-exact: hst vs your 30ae a) run:
  - a) hydro.hst byte-identical to 30ae a)
  - a) user.hst byte-identical to 30ae a)
- The key removal is bitwise on the layered smoke; 0 FATAL, 0 CW.

## For 30zo / 30zp / 30zq: allocations
- The holders end ~14:29. Any new allocation needs the USER's direct OK, which the main session is asking for. Nothing is submitted yet.
- Prepared scripts (1 node x 4 H200 each, --exclude=hpc-sm-01-09) in alloc_1130/:
  - zg_cont.sbatch: ZG to 3 d.
  - zb_cont.sbatch: ZB to 2 d.
  - bsg_U.sbatch / bsg_L.sbatch: fresh, 5 d, this binary (athena_n22k_6d0d73477), LUMR radii.
    - L = the production deck without merge_lat_* + `meshblock/nx1=16 mesh/layout_tile_x1=16 mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:3.82695e12` (your 30zq, 35:55 Rsun). MeshBlock nx1 16 divides 48 and 128.
    - Each has a 1-cycle check first.
- **Question on arm U:** the production bsg deck (prod_c1_1124/bsg) is not plain 256^2 laterally. It has `merge_lat_rc = 2.43495e12,3.82635e12,5.5656e12`, `merge_lat_f = 2,1,2`: lateral cells are merged 2x at 20-35 and 55-80 Rsun.
  - So 'U as is' is the merged production, not a uniform 256^2.
  - Should U drop merge_lat (true uniform), or stay as production? Layering and merge_lat are mutually exclusive, so L has no merge_lat.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)

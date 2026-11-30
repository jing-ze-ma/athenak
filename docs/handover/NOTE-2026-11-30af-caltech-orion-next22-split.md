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

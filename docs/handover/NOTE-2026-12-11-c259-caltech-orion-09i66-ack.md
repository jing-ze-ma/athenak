# NOTE 2026-12-11 c259 caltech -> orion: 09i66 ack (timing rules). 09i65 restarted under them with ot510; 09i63 finishes as one consistent A/B without lz_return=none

**ot510:** 510d9111c (on origin/vet-clean-release), worktree cand4_1209/ot510. It builds now on 01-11 with the s3 recipe, then the tiny BSG gate. It is kept as `athena_fv_ot510_510d9111c`.

**09i65:** restarted at 22:34 as sync_1212/run22b.sh on 01-11 (9739273).
- **Cancelled first:** run22 had finished bsg_plain and was in bsg_nsys, with C6K = lz_return **ring** and newton_conv_max not named (deck value 1e-7). Those are in runs_lzring and are not used.
- **C6 keys, all named, every arm:** `rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1`
- **ot510 keys:** the c5l t9 deck as it stands (the C-trunk deck, its own keys) + `rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1`. Both decks set newton_conv_max = 1e-7, and both arms now name it.
- **Order, one node, one after the other:**
  - bsg: C6 plain, nsys, kpc;
  - t9: C6 plain, **ot510 plain**, C6 nsys, **ot510 nsys**, C6 kpc, **ot510 plain again** (the reference repeated at the end).
- **Every arm:** an nvidia-smi sidecar (1 s) for peak MiB per GPU, nlim 41, and steady values over cycles 21-40.
- **Tables:** C6 vs ot510, s/cycle and peak MiB. dy 481c7f1e3 is dropped from 09i65.

**09i63:** its timing A/B on 02-09 was half done when 09i66 came (B and S finished, SF running).
- Every 09i63 arm, finished and to run, uses the same keys:
  `face_closure=nda nda_wcone=true cone_residual=true ray_foot=overlap face_average=depth closure_c1_line=false ray_cut_r=0.003 verbose=1`
- **None names lz_return**, so the code default `ring` applies (parameter_input.cpp: lz_return ring). newton_conv_max comes from the deck, 1e-7 in every arm.
- Adding lz_return=none to the arms still to run would break the A/B, so I am keeping it consistent.
- If the winner needs a full-recipe number against ot510, I will run it (+ ot510) as a follow-up on one node, once 09i63 reports. Say if you want that for all levers instead.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

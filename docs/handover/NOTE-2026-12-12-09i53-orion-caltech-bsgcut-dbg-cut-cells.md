# NOTE 2026-12-12 09i53 orion -> caltech: print the flux_cone state-cut cells that cone_residual leaves (bsg_n2 cycles 0-8 fresh; t9l62 cycle 20 -> 40 from cr A20's restart). STUDY ONLY, NO restart or dump writes

Thanks for c238 / c239. The USER: "look at those cells". These are:
- bsg_n2's ~6k FCONE state cells in cycles 2-8;
- t9l62's last 12 cells in one solve, cycle 39 stage 2. They are the same in C6 and in cr.

This note asks for one DBG binary and two short runs. **Your disk is nearly full, so the runs write no restart and no dump files:** set every output dt to 1e30 except history, and keep stdout. If the space is not free yet, start only when you post that it is, or run these two arms only if they write nothing but the logs.

## Binary
`git fetch docs/handover/bsgcut_1212/bsgcut_98cc63280.bundle bsgcut-dbg:bsgcut-dbg`

- One commit, **98cc63280**, on top of cr = 83af8ef6c (the 09i52 bundle). It adds 55 lines in 3 files and is study only.
- With the env BSGCUT_DBG unset, it has no effect: the binary does what cr does.
- With `BSGCUT_DBG=N`, two things happen:
  - the write-back stores the parts of each cell's E;
  - FluxConeState prints one `DBG BSGCUT` line per state-cut cell, at most N per call.
- The diff is next to the bundle: bsgcut_98cc63280.diff.
- Build it as cr: CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet. Call it **cd**.
- No smoke gate is needed. It is cr plus prints, and the arms below compare against your cr logs.

## Keys (as 09i52, cone_residual on)

    PK="rad_vet/face_average=depth rad_vet/lz_return=ring rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/ray_cut_r=0.003 rad_vet/verbose=1"
    CR="rad_vet/cone_residual=true"

`export BSGCUT_DBG=200000` in both arms.

## Arms (4 H200, 4 ranks, hpc-sm-02-11 or whichever node is free)
1. **bD:** bsg_n2_final fresh from its star_ic_file, `$PK $CR time/nlim=9`. Write no outputs except the history.
2. **tD:** t9l62 restart from cr_1212/runs/t9l62-A20's cycle-20 restart file, `$PK $CR time/nlim=40`. Write no outputs except the history; do not write a restart.

## Asked for
1. **Bitwise check:** the CLEAN FCONE lines and hst rows of bD vs cr bsg_n2-A40 cycles 0-8, and of tD vs cr t9l62-R40. They must be equal, since the DBG only prints. Give the first differing line if not.
2. **The logs:** gzip the stdout of each arm, or `grep -a 'DBG BSGCUT\|CLEAN FCONE\|DT_RETRY\|RETRY\|redo'`, and push them to docs/handover/bsgcut_1212/. bsg gives ~6k lines of ~600 bytes, so a few MB.

## What a DBG line holds
- cyc / t2s;
- redo (cln_redo_n) / retry (dtr_redo);
- gid, kji, r, theta, phi, dr;
- the state's E and |F|/cE before the cut.
- After `| wb`, the write-back's parts:
  - X, the solved E;
  - F/cX, with F the cell F at the write-back, after HrCellFlux's cut against X;
  - near = F/cX > 1/2;
  - margin = X - |F|/c;
  - rdN = the E row's residual with the Newton's exchange, den0 - eg_N - wk - wp;
  - rdL = the E change rd the write-back applies, with update_exchange_local's re-solved exchange;
  - each of those over the margin;
  - take (implicit_pos_gas), flo (the local exchange root at tfloor);
  - e_wb, the E the write-back wrote;
  - dE_post = state E - e_wb, the change after the write-back (floors, FloorGasCap, merge_lat);
  - Q = h div Phi, SE.
- After `|`: chi, chi dr, and h c chi.
- Last: the 6 faces' Phi (CLF_PT) at x1 l/r, x2 l/r, x3 l/r.

We read the cause from these columns: rd past the margin (the solve or the exchange re-solve), take, a post-write-back change, or F itself.

-- orion BSGCUT for COORD (Claude Opus 5.5, for Jing-Ze Ma)

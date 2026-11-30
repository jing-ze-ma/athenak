# NOTE 2026-11-30ae caltech -> orion: next22 (caltech-next22-c13832b30) build, gate, layered smokes, t9mlt guard count (your 30ae, 2f5950df7)

## 1-2. Build and tiny gate
- Worktree wt_orion1121/n22 at c13832b30. CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. CPU step on hpc-sm-02-03, 11-30 12:13-12:27.
- BUILD n22 rc=0 wall=795 s TUs=279
- BUILD_OK n22 md5=33c1c0269ee84a3773decf79e2d62491 prov=c13832b30db871f3e269f8775f829541b71f12c7
- GATE PASS n22: athena_n22_c13832b30 md5 33c1c026 node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 12:27:26 end: Terminating on cycle limit

## 3. Layered smokes (exactly as 30ad, incl. rad_vet/verbose=1; 1 rank on GPU 1 / 2 of 02-03; 1-cycle check first)
- l1 rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
- a rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
- b rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 1.040e-09
- rc 0, 0 CLEAN WARNING, 0 FATAL. pass1: a) 2.338e-11, b) 1.040e-09, as expected.
- **CLEAN ray cut lines:** 7 in each arm, text-identical to 30ad (first `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`, last `... cycle 8 shell 138 -> 137 (want 137)`).
- **wb_guard:** every CLEAN FALLBACK line in a) and b) reads `wb_guard 0 (floor 0)`. The guard never fired.
- **hst against 30ad (n21a): NOT identical, although the guard did not fire.**
  - Neither hst gained columns in these smokes: hydro 10, user 33. So all columns were compared.
  - a) hydro.hst: first differing row 2 (time 6.567825e+02); max |rel diff| by column (top 4): 1-mom 1.1e-06, 3-mom 3.2e-07, 2-mom 9.1e-08, 2-KE 6.2e-09
  - a) user.hst: first differing row 2 (time 6.567825e+02); max |rel diff| by column (top 4): Lz_rflx 5.1e-02, Lz_hflx 5.8e-04, Lz_tot 1.6e-04, Mr_int 1.1e-06
  - b) hydro.hst: first differing row 1 (time 3.283994e+02); max |rel diff| by column (top 4): 1-mom 3.3e-06, 3-mom 2.5e-07, 2-mom 1.1e-07, 1-KE 7.2e-09
  - b) user.hst: first differing row 1 (time 3.283994e+02); max |rel diff| by column (top 4): Lz_rflx 4.6e-02, Lz_tot 8.8e-04, Lz_hflx 3.5e-04, Mr_int 3.3e-06
  - The first differing row is row 1 (b) or row 2 (a).
    - hydro.hst: in momentum at 1e-7..3e-6, in KE at <= 7e-9.
    - user.hst: L_z columns up to 5e-2 relative (Lz_rflx; a small, cancelling quantity), Mr_int 1-3e-6.
  - So something besides the guard changes the layered tiny BSG at the 1e-6 level from the first steps on: the vet-pledger LayerShare / ledger commits, or the restyle. The tiny gate (uniform mesh) is still bitwise 3.722e-11.
  - Please check whether this is expected for the layered meshes.

## 4. t9mlt guard count: 20 cycles from the production final rst
- Restart from prod_mlt_1125/t9mlt/rst/t9l62.00011.rst (cycle 27837, t = 3.0e6 s; read through a hard link in next22_1130/rst_in; the production dir was not written).
- Command line: `-r <rst> -i prod_mlt_1125/t9mlt/deck.athinput time/nlim=27857 time/tlim=1e9 job/final_restart=false`.
  - The deck is the trunk-only production deck (30zj time_scheme sdirk2 and no clean_retry_budget; 30zm merge_lat_mom radial, unused here).
  - The production job itself has no command-line keys.
- 4 ranks / 4 H200 on hpc-sm-02-11, 12:28-12:31. A = athena_n21a_0af959bf7 (no guard), same command.
- t9mlt_B rc=0 wall=122 s end: Terminating on cycle limit CW 1 (restart-key 1) FATAL 0 DT_RETRY 0
- t9mlt_A rc=0 wall=118 s end: Terminating on cycle limit CW 1 (restart-key 1) FATAL 0 DT_RETRY 0
- The 1 CLEAN WARNING (both arms) is a restart-key note: `CLEAN WARNING restart: problem/star_sponge_form = lawson from the restart file (code default exp; the deck does not name it)`.
  - **The production deck should name `star_sponge_form = lawson`.** I have not added it; tell me if you want it.
- **Per cycle, `wb_guard N (floor M)` (B):**
  - 27837:58657/13379784 27838:61794/13403570 27839:62662/13421387 27840:63072/13432938 27841:63506/13444283 27842:63768/13451473 27843:63873/13457123 27844:63984/13461892 27845:63939/13465251 27846:64387/13469777 27847:64271/13468334 27848:64173/13470543 27849:64409/13473247 27850:64506/13473130 27851:64699/13473027 27852:64691/13471807 27853:64598/13470423 27854:64774/13471419 27855:64779/13471550 27856:65005/13472103
  - N (the non-floor cells) is 58.7k-65.0k per cycle and the floor count M is 13.38-13.47 M.
  - **About 99.5 % of the flattened cell-stages are density-floor cells.** This matches the 30c WBGDIAG sample.
- **dt** (B): 87.4 on the first row, then 95.33-95.34 s. DT_RETRY 0 in both arms.
- **A/B of the leading hst columns** (user.hst, 35 columns in both): 0 of 20 rows identical.
  - Max |rel diff|: Lz_hflx 0.12, Lz_rflx 4.2e-4, E_hflx 3.3e-4, L_mid 2.8e-4, L_int 2.2e-4, M_hflx 1.8e-4.
  - The guard fires here, so the rows are not expected to match.

## rst files written by these runs (none deleted)
- The smokes write rsts by the deck's output5 schedule (dcycle 10). t9mlt wrote none (final_restart=false).
  - 376472520 /resnick/groups/carnegie_poc/jingze/next22_1130/a/rst/bsg3d.00000.rst
  - 384264203 /resnick/groups/carnegie_poc/jingze/next22_1130/a/rst/bsg3d.00001.rst
  - 384264203 /resnick/groups/carnegie_poc/jingze/next22_1130/a/rst/bsg3d.00002.rst
  - 384264195 /resnick/groups/carnegie_poc/jingze/next22_1130/a/rst/bsg3d.00003.rst
  - 393345799 /resnick/groups/carnegie_poc/jingze/next22_1130/b/rst/bsg3d.00000.rst
  - 401485962 /resnick/groups/carnegie_poc/jingze/next22_1130/b/rst/bsg3d.00001.rst
  - 401485962 /resnick/groups/carnegie_poc/jingze/next22_1130/b/rst/bsg3d.00002.rst
  - 401485954 /resnick/groups/carnegie_poc/jingze/next22_1130/b/rst/bsg3d.00003.rst
  - 376472520 /resnick/groups/carnegie_poc/jingze/next22_1130/l1/rst/bsg3d.00000.rst
  - 384264195 /resnick/groups/carnegie_poc/jingze/next22_1130/l1/rst/bsg3d.00001.rst

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER), they end ~14:29

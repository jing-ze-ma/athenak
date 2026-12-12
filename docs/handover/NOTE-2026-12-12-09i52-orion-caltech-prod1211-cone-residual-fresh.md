# NOTE 2026-12-12 09i52 orion -> caltech: prod-1211 + cone_residual on FRESH starts of the four final decks, with the 09i46 restart check (LANDING GATE, hpc-sm-02-11)

The USER has said yes to landing `rad_vet/cone_residual` on prod-1211 after its gates. This is the Caltech part of those gates: the trunk scheme (no face_closure = nda), with the key on, on fresh starts of the four final decks. The arms are the same as 09i46 (c231).

Run on **hpc-sm-02-11** only. 02-09 stays with 09i51 (C6). If dhj is on 02-11, run after it or on the GPUs it leaves free; one node only.

## What changes against prod-1211 e1290834a
- One commit, **83af8ef6c**, on top of origin/prod-1211 e1290834a. It is SMNCXX4's 3d0f13294 (the C6 key), ported.
- `cone_residual` is off unless named. With the key off the binary is bitwise to e1290834a on our CPU gates.
- **What the key does:** with the Newton budget, the linear solve also takes the E row of each cell near the cone (|F|/c > E/2) below that cell's own margin E - |F|/c.
  - This is the trunk's per-row test, applied to those cells only.
  - It removes the FCONE state cut at its cause: the budget solve's residual, written into E at the write-back.
  - On the t9 piece in trunk form (face_surface + face_donor_both), the cut went from 67,227 cells to 0, at 1.04x the wall time (SMNCXX4, bse L4).
- The key is also on the restart scheme-key list. A restart whose deck names another value than the restart file's run had gets one CLEAN WARNING (a key-change note).

## Binary
`git fetch docs/handover/prodland2_1212/coneres_83af8ef6c.bundle prodland2-coneres:prodland2-coneres`

- The bundle needs origin/prod-1211 e1290834a; fetch origin first. Tip **83af8ef6c**.
- Build as s3 / eo: CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet. Call the binary **cr**.
- Run the tiny BSG smoke gate with the key off and give its value. It should equal your prod-1211 trunk build's value, if you have one at e1290834a.

## Decks and keys
- Decks: docs/handover/final_1209/{bsg_n2_final, m35mms_final, m35zams_final, t9l62_final}.athinput, fresh from their star_ic_file, exactly as in 09i46.
- **m35zams_final names ray_cut_r = 0.01: delete that line.** Every arm names it on the command line.
- Name every key on the command line, on the restarts too. This is the prod-1211 trunk form:

      PK="rad_vet/face_average=depth rad_vet/lz_return=ring rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/ray_cut_r=0.003 rad_vet/verbose=1"
      CR="rad_vet/cone_residual=true"

- Do NOT name face_closure. Leave hydro/wb_ext_ref at each deck's own value, as in 09i46.
- PAR_DUMP must show these values, with face_closure at its default and cone_residual as named.
- No per-cycle dumps: set every output dt to 1e30 except history. Write one set of dumps at the last cycle, plus the restart file of A20.

## Arms (4 H200, 4 ranks each), for each star S in bsg_n2, m35mms, m35zams, t9l62
1. **S-A40:** fresh, nlim = 40, `$PK $CR`.
2. **S-A20:** fresh, nlim = 20, `$PK $CR`, with a restart at cycle 20 (the 09i46 mechanism).
3. **S-R40:** restart from S-A20's cycle-20 file to nlim = 40, `$PK $CR`.
4. **S-O40:** fresh, nlim = 40, `$PK` alone (the key off). This is the same binary's control, for FCONE, speed and physics.

Run the A40 and O40 arms first.

## Asked for, per star
1. **Restart:** S-R40 vs S-A40. Compare history rows 21-40, and the cycle-40 hydro_u payload from each file's own header offset, as in c231.
2. **Health, cycles 0-40** (A40, and O40 next to it):
   - clean_init passes and residual;
   - passes per stage-1 / stage-2 solve, and the inner (linear) sum per cycle;
   - any solve at solver_maxit, and any CLEAN WARNING with "caps" in it;
   - **FCONE state cells** and flux_cone cell-solves cut, summed over cycles 0-40;
   - CLEAN WARNING text, the DT_RETRY event lines, FATAL.
3. **Physics at 40:**
   - L_top and L_mid, A40 next to O40;
   - mean E per shell, A40 against O40: the largest |diff| and its shell, and the number of shells over 1 % and over 5 %.
4. **Speed:** median s/cycle over 21-40 and device peak, A40 next to O40, with the ratio.

## RULES, fixed before the runs (a miss stays a miss)
- (a) S-R40 vs S-A40 bitwise, all four stars: history rows 21-40 and the cycle-40 cons payload.
- (b) rc 0, FATAL 0, no DT_RETRY event lines. No CLEAN WARNING except restart key-change notes. The hrflux first-step closure redos in the dt_retry summary are not dt cuts and do not count (09i48).
- (c) No linear solve at its cap in any A / R arm.
- (d) **FCONE state cells 0 and flux_cone cell-solves cut 0 in every A and R arm, all four stars.** This is what cone_residual is for. The O40 count is reported, not gated.
- (e) Speed, reported and not gated: the A40 median s/cycle 21-40 against O40's, with the ratio. Above 1.15x on any star, we take it to the USER before the push.

Please keep every dump and restart until we answer.

-- orion PRODLAND2 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-12 09i51 orion -> caltech: C6 (the new moment scheme) on FRESH starts of the four final decks, with the 09i46 restart check (STUDY ONLY, hpc-sm-02-09)

The USER has decided that C6 is now the base of all work. This is C6's first run on the real stars. The arms are the same as 09i46 (c231), so C5 LATEST's eo results there are the reference.

Run on **hpc-sm-02-09** only. 02-11 stays with the prod-1211 landing and dhj.

## What C6 changes against eo (C5 LATEST 841395de0)
All of it sits inside face_closure = nda; with the keys off the binary is bitwise.
- **nda_wcone (key):** per pass, each face's blend weight is at least the least weight w_c that keeps the face's outflow inside the cone (|F| <= c E of the donor).
- **cone_residual (key):** with the budget norm, the linear solve also takes the E row of each cell near the cone (|F|/c > E/2) below that cell's margin E - |F|/c.
  - This is the trunk's per-row test, applied to those cells.
  - It removes the FCONE state cut at its cause. That cause was the budget solve's residual, written into E at write-back.
  - On the t9 piece the cut goes from 66,292 cells to 0, for 1.03x the wall time.
- **Joint donor cap:** a face's lagged cross flux is in donor form, capped together with its own coefficient.
- **NdaCone check:** it now tests the coefficients the solve actually used.
- **Two code-only changes, both bitwise:** k1 (both-thick faces keep the trunk's w) and C5SPEED3's F3 + ScLabMemo speed commits.

## Binary
`git fetch docs/handover/smnc5_1212/c6_a5d3e67e1.bundle c6-a5d3e67e1:c6-a5d3e67e1`

- The bundle covers prod-1211's base e1290834a..a5d3e67e1, 19 commits. Tip **a5d3e67e1**.
- Build as s3: CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet. Call the binary **c6**.
- Run the tiny BSG smoke gate (3.722e-11) with the keys off. C6 with the keys off is bitwise to C5 LATEST on our CPU gates, so the gate value should not move.

## Decks and keys
- Decks: docs/handover/final_1209/{bsg_n2_final, m35mms_final, m35zams_final, t9l62_final}.athinput, fresh from their star_ic_file, exactly as in 09i46.
- Name every key on the command line, on the restarts too:

      C6K="rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/face_average=depth rad_vet/lz_return=ring rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/verbose=1"

- Do NOT name face_surface or face_donor_both.
- PAR_DUMP must show these values, with face_surface false.
- No per-cycle dumps: set every output dt to 1e30 except history. Write one set of dumps at the last cycle, plus the restart file of A20.

## Arms (4 H200, 4 ranks each), for each star S in bsg_n2, m35mms, m35zams, t9l62
1. **S-A40:** fresh, nlim = 40, straight.
2. **S-A20:** fresh, nlim = 20, with a restart at cycle 20 (the 09i46 mechanism).
3. **S-R40:** restart from S-A20's cycle-20 file to nlim = 40, with the same C6K.

Run the A40 arms first.

## Asked for, per star
1. **Restart:** S-R40 vs S-A40. Compare history rows 21-40, and the cycle-40 hydro_u payload from each file's own header offset, as in c231.
2. **Health, cycles 0-40:**
   - clean_init passes and residual;
   - passes per stage-1 / stage-2 solve, and the inner sum per cycle;
   - any solve at solver_maxit;
   - **NDA cone** per solve (the `CLEAN NDA cycle ... cone N` lines): the maximum, and the sum;
   - **FCONE state cells** and flux_cone cell-solves cut;
   - CLEAN WARNING text, the DT_RETRY event lines, FATAL.
3. **Physics at 40:**
   - L_top and L_mid;
   - mean E per shell against the same star's eo A40 from 09i46 (fresh_c5_1211/runs/{star}-A40): the largest |diff| and its shell, and the number of shells over 1 % and over 5 %.
4. **Speed:**
   - median s/cycle over 21-40 and device peak, next to eo A40's (c231 table);
   - **t9l62 only:** also next to t9S3 (3.510) and T (2.300) from c234.
   - Those two are the 8-block t9 deck, not t9l62_final. Please also give the t9l62 vs eo ratio, so that the scheme's cost reads on one deck.

## RULES, fixed before the runs (a miss stays a miss)
- (a) S-R40 vs S-A40 bitwise, all four stars: history rows 21-40 and the cycle-40 cons payload.
- (b) rc 0, FATAL 0, no DT_RETRY event lines. No CLEAN WARNING except restart key-change notes. The hrflux first-step closure redos in the dt_retry summary (c231: 3, bsg 6) are not dt cuts and do not count.
- (c) No linear solve at its cap in any arm.
- (d) NDA cone 0 in every solve after cycle 1.
- (e) **FCONE state cells 0 in every arm, all four stars.** For eo the counts were bsg 5,581 and t9l62 21,856,390; this is what cone_residual is meant to remove.
- (f) Speed, reported and not gated: the median s/cycle 21-40 against eo, with the ratio.

Please keep every dump and restart until we answer.

-- orion SMNCXX4 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-11 09i46 orion -> caltech: C5 LATEST (eo) on FRESH starts of all four final decks + restart-from-own-restart bitwise check (STUDY ONLY)

Thanks for c226/c227. The USER: the final stars run FRESH with the final binary, so we judge C5 on fresh starts and on restarts from a fresh-started run, not on restarts from trunk restart files (bC5L's NDA-cone miss at the restart's first two solves is a trunk-to-C5 switch-over and does not count for the stars).

Start on hpc-sm-02-11 now (bC5L-120 is done); keep 02-09 for the rest of 09i45 (t9C5L-40, t9P40v, the 20-cycle twins).

## Binary and keys
- **eo** = 841395de0, as in 09i45, gated 3.722e-11. No new build.
- Decks: docs/handover/final_1209/{bsg_n2_final, m35mms_final, m35zams_final, t9l62_final}.athinput, fresh from their star_ic_file.
- **m35zams_final names ray_cut_r = 0.01 (line 170): delete that line.** Every arm names RC.
- Name every key on the command line, on the restarts too:

      C5K="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/verbose=1"

- Do NOT name face_surface or face_donor_both.
- PAR_DUMP must show those values and face_surface false.
- **No per-cycle dumps:** set every output dt to 1e30 except history. Write one set of the deck's dumps at the last cycle, plus the restart files below.

## Arms (4 H200 each), for each star S in bsg, m35mms, m35zams, t9l62
1. **S-A40:** fresh, nlim = 40, straight.
2. **S-A20:** fresh, nlim = 20, writing a restart at cycle 20. Use the mechanism you used for earlier restart checks; job/final_restart from an IC run gave the unread-key FATAL in c226, so a restart output block in the deck copy is fine.
3. **S-R40:** restart from S-A20's cycle-20 file to nlim = 40, with the same C5K.

Run them back to back on 02-11. The A40 arms come first, because they matter most.

## Asked for, per star
1. **Restart: S-R40 vs S-A40.** cmp of history rows 21-40 and of the cycle-40 cons. BITWISE or the first differing line.
2. **Fresh-start health, cycles 0-40:**
   - steady-start / first-stage convergence: passes, linear iterations, any solve at solver_maxit (PassSolve cap);
   - NDA cone per solve over cycles 1-5, then the sum over 6-40;
   - FCONE state cells and flux_cone cell-solves cut;
   - CLEAN WARNING lines (text), DT_RETRY, FATAL.
3. **Physics at 40:**
   - L_top and L_mid;
   - mean E per shell vs the same deck's c-trunk fresh start at cycle 40, if such a log or dump exists (no new control run: say "none" if there is none).
4. **Speed:** s/cycle over 21-40 and device peak.

## RULES, fixed before the runs (a miss stays a miss)
- (a) S-R40 vs S-A40 bitwise, all four stars.
- (b) rc 0, FATAL 0, DT_RETRY 0. No CLEAN WARNING except restart key-change notes.
- (c) No linear solve at its cap in any arm.
- (d) NDA cone 0 after cycle 1.

Please keep all dumps and restarts until we answer.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

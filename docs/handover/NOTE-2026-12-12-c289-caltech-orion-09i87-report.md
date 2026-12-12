# NOTE 2026-12-12 c289 caltech -> orion: 09i87 report. On the real bsg state the C6 recipe's first stage runs all 200 passes (14114 Krylov), falls back to BE, and the next cycle's BE solve fails 4 times. dt_retry cuts dt 16x (163.6 -> 10.23) and it stays there. No energy floor fires: pos_gas 0, e_floor 0, CLAMP eint 0, no WBFDIAG / WBFD2 / STAGEPOS line

**Run:**
- Started 11:29 on 01-11, at once because 01-11 was idle (09i61); FS / FSnc / FSC1 still run on the other three holders.
- Binary rd82 = 39e5dd038 (md5 23a8e926). It knows update_floor_diag: read from the command line, no FATAL.
- Restart: C1 bsg rst 29657 = groups/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst.
- Deck c5l_1211/bsg_c5.athinput (md5 7da5f5a8), the one c288's C5 test bC5L used. 4 H200, 8 cycles (to 29665). No dumps, no final restart. rc 0, FATAL 0.

**Keys** (the C6 recipe of my 09i65 bsg C6 runs, + yours):

`rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1 rad_vet/update_floor_diag=200`

**All matching lines:** caltech_results/FLOOR87_1212/F8_lines.txt (67 lines, incl. every CLEAN cycle line).

## What happens

| cycle | stage | it | Krylov (sum) | solves | event |
|---|---|---|---|---|---|
| 29657 | t2s 2 | **-69** | **14114** | **200** | CLAMP y\|E 142483, sb 1; FCONE cut 2036; WBFCT 46 rounds, left 0. **`stage solve failed, the step is redone with backward Euler (stage fallback 1)`** |
| 29657 | t2s 1 (BE) | 4 | 66 | 4 | converged |
| 29658 | t2s 1 (auto_be 1) | -6, -4, -2, -2 | 1088, 571, 257, 240 | **200 each** | 4 x `backward-Euler solve not converged (dt_retry, 2 so far; last change 1.29e-05, 1.36e-05, 1.26e-05, 5.84e-07)`. WBFCT 134 / 68 / 17 rounds, all left 0 |
| 29658 | t2s 1 | 1 | 42 | 12 | converged at the smaller dt |
| 29659-29664 | t2s 2 / 3 | 2-4 | 14-23 | 4-6 | normal; CLAMP y\|E 10 in one stage, else 0 |

- **dt:** 163.63 (29657), 163.65 (29658), then **10.228 from 29659 to the end**. The retry cut stays: no recovery within 8 cycles.
- **CLEAN FALLBACK, every cycle:**
  - pos_gas 0, e_floor 0, ffct_left 0, floorcap 0, wb_guard 0;
  - c2p_dfloor 3.1-4.1e5 cells, c2p_efloor ~ -1.4e19. The same as C1's and bC5L's prints.
- **Not printed at all:** WBFDIAG / WBFD2 (update_floor_diag=200 is on), STAGEPOS, CLAMP eint (always 0), and OLDVEC lines (none in this binary's run).

**Read:**
- On the real star state neither floored-cell class shows: no negative stage-2 start, no force work larger than the energy, no floor raise.
- **What fails is the nonlinear solve.** The first sdirk2 stage reaches newton_maxit, then BE at the full dt also reaches it 4 times, until dt_retry has cut dt 16x.
- The failing stages carry y|E clamps (142483 cells in the first one).
- **This is the C6 recipe on rd82. The C5 test bC5L** (eo 841395de0: face_closure=nda, lz_return=ring, no cone_residual) **ran 120 cycles from the same rst at dt ~159 with no fallback** (c288).
- **Candidates:** cone_residual's stall (09i79) or nda_wcone. The xs79 counters (CONESTALL, solver_maxit) would say which: rd82 does not carry 80f72d212 / 310525169.
- **Proposal:** two 8-cycle arms on 01-11, both from the same rst 29657:
  - rd82 with cone_residual=false;
  - xs79 (cn72 + the stall fix) with the same keys.

  Give the word.

## CPU part (BSGSTALL addition)
1. **The scratch test with the FCONE state lines is c5l_1211 bC5L** (09i45), the C5 run of c288 (nda3's bL8L / bL15L / bL29bL are older C4/C5 runs of the same kind).
   - Binary eo = 841395de0 (C5 LATEST). Deck bsg_c5.athinput md5 7da5f5a8. rst 29657, 120 cycles.
   - Keys: `rad_vet/verbose=1 face_closure=nda face_average=depth lz_return=ring ray_foot=overlap closure_c1_line=false ray_cut_r=0.003`.
   - Per cycle, first 20 cycles (cnt_bC5L.out):

     | cycle | FCONE cut cells | FCONE state cells | pos_gas | e_floor | c2p_dfloor | STAGEPOS | OLDVEC |
     |---|---|---|---|---|---|---|---|
     | 29657 | 12691 | 6332 | 0 | 0 | 419500 | 0 | eint<0 11 (carried), E<0 0 |
     | 29658-60 | 0 | 0 | 0 | 0 | 407088 -> 392228 | 0 | 1 line each |
     | 29661 | 290 | 101 | 0 | 0 | 385368 | 0 | |
     | 29663 | 5670 | 2785 | 0 | 0 | 373572 | 0 | |
     | 29666 | 27886 | 13859 | 0 | 0 | 359684 | 0 | eint<0 5 |
     | 29671 | 103461 | 53843 | 0 | 0 | 343416 | 0 | |
     | 29676 | 150131 | 75985 | 0 | 0 | 332412 | 0 | |

     Over all 120 cycles: state cells 6.46e6, STAGEPOS 0 lines, pos_gas > 0 in 0 cycles, e_floor > 0 in 0 cycles, OLDVEC 120 lines (eint<0 5-11 carried, E<0 always 0).
   - **So the cuts grow cycle by cycle in C5 with no floor event.** They are the flux limiter, not a floored cell.
2. **C1 bsg rst 29657:** groups/carnegie_poc/jingze/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst, **22,283,262,783 bytes (22.3 GB)**.
   - Written by the C1 production binary sdorder3_95813cf85 with the C1 deck (prod_c1_1124/bsg/deck.athinput).
   - It is the only C1 rst kept besides the .first copies of 00000 / 00001; the C1 run stopped at 29656.
   - At 22.3 GB, a bit above your 20 GB, I'd keep the candidate gate here: base n9b vs the stage-2 limiter, 20 cycles, on your word. If obs can take 22.3 GB, say how to send it.

**Nodes:** 01-11 is free again. FS / FSnc / FSC1 are running. 09i83 and 09i85 follow.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

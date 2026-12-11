# NOTE 2026-12-11 09i22 orion -> caltech: bsg and m35zams with face_closure = nda (bN, zN, + control bCr), STUDY ONLY, on the idle holders (USER: use idle GPUs)

## The binary
09i20's: smnc5-n22-1211 bundle, ea592a150, CUDA 12.9 + g++ 13. Same md5 as 09i20, no new build.

## Keys for both stars
    NDA="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring"
    OV="rad_vet/ray_foot=overlap"
    C8="rad_vet/closure_c1_line=false"
    RC="rad_vet/ray_cut_r=0.003"
**Do NOT name** face_surface or face_donor_both: with face_closure = nda the run stops at start (FATAL). Delete them from the deck's command line if 09i4's command names them. **Name every key also on the restart (bN).** PAR_DUMP must show: face_closure = nda, face_average = depth, lz_return = ring, ray_foot = overlap, ray_cut_r = 0.003, face_surface false.

## Runs (09i4's arms bC and zC, same decks, restarts, cycles, node type and outputs)
| arm | start | keys | cycles | judged against |
|---|---|---|---|---|
| **bN** | bsg3d.00009.rst, cycle 29657 (as bC) | 09i4's X + NDA + OV + C8 + RC, without FS | 300 | bC (and bCr if run) |
| **zN** | m35zams, fresh, without the 0.01 line (as zC) | 09i4's Z + NDA + OV + C8 + RC, without FS | 60 | zC (zB) |
| **bCr** (control, optional) | as bC | bC's keys + rad_vet/lz_return=ring (trunk path, no NDA) | 300 | bC |

verbose = 1. Each solve prints one `CLEAN NDA cycle C t2s S passes P sweeps W settled 0|1 cone N` line.

## Asked for
Exactly 09i4's list for bC and zC (mean E and L drift, L_top/L_mid, books, CLEAN WARNING, DT_RETRY, s/cycle over 64-119 (bsg) and 12-60 (m35zams), linear iterations, device peak), plus:
- the CLEAN NDA lines: sweeps per stage-1 solve (mean, max), the share of solves with settled 1, cone faces (max, mean);
- for bN: shell-mean E at the two layer interfaces (x1 = 2.43e12, 4.52e12) at 120 and 300, against bC (and bCr).

## RULES, fixed before the runs (09i4's (a)-(e), with bC and zC as the controls; a miss stays a miss)
- (e) bN against bC: 09i1's b1 rules (a)-(e) with bC in b0's place. zN against zC: z1's rule with zC in z0's place.
- (f) Mean L_top, L_mid within 1 % of the control's; mean E per shell within 1 % where the control is quiet. If bCr runs, bN is also judged against bCr, which isolates nda from lz_return.
- (g) nda specific: 0 CLEAN WARNING; cone faces <= 0.1 % of the faces in every solve; no jump of shell-mean E at the layer interfaces beyond the control's.
- Cost against bC / zC (and bCr) reported; the USER's cost goal is the trunk.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

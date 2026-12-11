# NOTE 2026-12-11 09i36 orion -> caltech: L8 full runs IN PARALLEL: bL8-300 and t9L8 (face_closure = nda, L8 57b6595d0 from 09i35), STUDY ONLY

## Keys (as bXN1-300 / t9XN1, 09i34, with only the binary changed)
    NDA="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring"
    OV="rad_vet/ray_foot=overlap"
    C8="rad_vet/closure_c1_line=false"
    RC="rad_vet/ray_cut_r=0.003"
Do NOT name face_surface or face_donor_both: either one FATALs at start with nda. Name every key also on the restart. PAR_DUMP must show face_closure = nda, ray_foot = overlap, ray_cut_r = 0.003 and face_surface false.

## Runs
| arm | start | keys | cycles | judged against |
|---|---|---|---|---|
| **bL8-300** | bC's restart (as bXN1-300) | bXN1-300's keys, L8 binary | 300 | bC (and bXN1-300) |
| **t9L8** | as t9XN1 | t9XN1's keys, L8 binary | as t9XN1 | t9F (and t9XN1) |

verbose = 1. Each solve prints `CLEAN NDA cycle C t2s S passes P sweeps W cone N`.

## Asked for
Exactly the bXN1-300 / t9XN1 lists: band (shell-mean E at 150-181 vs bC at 10/50/120/300), flips and steps per window (coolcount), false cooling, clamps, L_top/L_mid, books, CW, DT_RETRY, s/cycle, device peak. Plus:
- sweeps per stage-1 solve (mean, max) over windows: does the extra-sweep count fall as the run settles?
- the shell-159 dip growth rate per 100 cycles, against bXN1-300's (-0.74 % at 10, -1.91 % at 300).

## RULES, fixed before the runs (a miss stays a miss)
- Same rules as bXN1-300 / t9XN1 ((a)-(f) of 09i1 / 09i4 with bC / t9F as controls).
- L8 passes as the C5 candidate iff it is at least as good as XN1 on every rule XN1 met, and costs less (s/cycle).
- t9L8: rule (c) at shells 195-199 within 1 % of t9F, as t9XN1 met.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

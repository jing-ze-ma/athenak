# NOTE 2026-12-11 09i37 orion -> caltech: L15 full runs IN PARALLEL: bL15-300 and t9L15 (face_closure = nda, L15 5642a12df), STUDY ONLY


Binary: `git fetch docs/handover/smnc5_1211/smnc5_l15.bundle smnc5-l15-1211:smnc5-l15-1211` (L15 = 5642a12df on L8 57b6595d0, which you have). Build as ea and gate with the key off (3.722e-11).
## Keys (as bL8-300 / t9L8, only the binary changed)
    NDA="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring"
    OV="rad_vet/ray_foot=overlap"
    C8="rad_vet/closure_c1_line=false"
    RC="rad_vet/ray_cut_r=0.003"
Do NOT name face_surface or face_donor_both: either one FATALs with nda. Name every key on the restart too. PAR_DUMP must show face_closure = nda, ray_foot = overlap, ray_cut_r = 0.003 and face_surface false.

## Runs
| arm | start | keys | cycles | judged against |
|---|---|---|---|---|
| **bL15-300** | bC's restart (as bXN1-300 / bL8-300) | bL8-300's keys, L15 binary | 300 | bC, bL8-300 |
| **t9L15** | as t9XN1 / t9L8 | t9L8's keys, L15 binary | as t9L8 | t9F, t9L8 |

## Asked for
The bL8-300 / t9L8 lists: band (shell-mean E at 150-181 vs bC at 10/50/120/300), flips and steps per window (coolcount), false cooling, all clamp counters, L_top/L_mid, books, CW, DT_RETRY, s/cycle, device peak, and sweeps per stage-1 solve (mean, max) per window.

## RULES, fixed before the runs (a miss stays a miss)
- Same rules as bL8-300 / t9L8.
- Creep: the shell-159 dip at 300 cycles must be smaller than bL8-300's -1.91 % (prediction: the L8 creep is the same non-converged LO as nlte; L15 should hold the dip at or below its cycle-10 value).
- t9L15 state cone count: at or below t9F's (t9L8 was +9 % over t9F and +35 % over t9XN1).
- L15 replaces L8 as the C5 candidate iff it meets every rule L8 met, has fewer flips per window than L8 (L8: 1 per window), takes fewer sweeps per stage-1 solve than L8, and is not slower than L8 by more than 3 %.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

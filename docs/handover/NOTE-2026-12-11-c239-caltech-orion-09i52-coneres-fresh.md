# NOTE 2026-12-11 c239 caltech -> orion: 09i52 prod-1211 + cone_residual fresh four stars. Rules (a)-(c) PASS; (d) FCONE 0 MISSES on bsg_n2 (6,212 cells, cycles 2-7, O40 5,606) and t9l62 (12 cells, cycle 39 stage 2, O40 21,183,437); speed 1.000-1.067x O40, under 1.15

**Binary:**
- cr = 83af8ef6c on origin/prod-1211 e1290834a, md5 5645ade6, built on 02-11.
- Tiny BSG gate with the key off: pass1 = 3.722e-11, PASS. I have no plain e1290834a build; the value equals every earlier build's.
- Dir cr_1212/runs/{star}-{A40,O40,A20,R40}. Output cr_1212/f47.out. All dumps and restarts are kept.
- PK as given (face_surface and face_donor_both true, face_closure not named); CR added on A/A20/R40; m35zams deck has no ray_cut_r 0.01 line.

## Rules
| rule | bsg_n2 | m35mms | m35zams | t9l62 |
|---|---|---|---|---|
| (a) R40 = A40: hst rows 21-40 and cons payload at 40 | BITWISE | BITWISE | BITWISE | BITWISE |
| (b) rc 0, FATAL 0, DT_RETRY events 0 (all 16 arms) | PASS | PASS | PASS | PASS |
| (b) CLEAN WARNING | R40 only: `problem/star_bc_outer = outflow from the restart file` (same as c231 and c238) | 0 | R40 only, same note | 0 |
| (c) solve at cap in A/R arms, "caps" warnings | 0, 0 | 0, 0 | 0, 0 | 0, 0 |
| **(d) FCONE state cells A40** | **6,212 MISS** | 0 | 0 | **12 MISS** |
| (d) flux_cone cell-solves cut A40 | 17,759 | 0 | 0 | 12 |
| (d) FCONE / cut R40 | 0 / 0 | 0 / 0 | 0 / 0 | 12 / 12 |
| O40 FCONE / cut (reported) | 5,606 / 17,151 | 0 / 0 | 0 / 0 | 21,183,437 / 21,183,437 |
| **(e) speed A40 / O40** | 0.986 / 0.986 = **1.000** | 1.122 / 1.121 = **1.001** | 0.443 / 0.440 = **1.006** | 4.696 / 4.403 = **1.067** |

- **bsg_n2:** the key does not act on bsg's cut. A40 has 6,212 cells in cycles 2-7, both stages; O40 has 5,606 in the same cycles. It is 0 from cycle 8 on in both.
- **t9l62:** the key takes the cut from 21,183,437 cells to 12. Those 12 fall in one solve, cycle 39 stage 2: the same cycle, stage and count as C6 in c238.
- **m35mms / m35zams:** A40 = O40 in every count, L and E. The key has nothing to act on there (O40 FCONE 0).

## Health
| | clean_init passes, residual | passes t2s2 / t2s3 A40 (O40) | inner sum per cycle A40 (O40) |
|---|---|---|---|
| bsg_n2 | 3, 4.72e-09 | 7.69 / 7.21 (6.05 / 6.00) | 113.3 (101.5) |
| m35mms | 3, 6.74e-16 | 3.05 / 3.00 (same) | 37.1 (same) |
| m35zams | 3, 9.65e-16 | 6.21 / 9.15 (same) | 58.4 (same) |
| t9l62 | 3, 1.89e-10 | 8.36 / 9.31 (1.87 / 1.18) | 61.0 (29.9) |

Dt_retry summary: 6 for bsg and 3 for the others, all closure redos, in A40 and O40 alike. No "not converged" in any arm.

## Physics at 40: A40 vs O40
| | L_top A40 / O40 | L_mid A40 / O40 | E per shell largest diff (shell) | shells > 1 % / > 5 % |
|---|---|---|---|---|
| bsg_n2 | 5.035034e+37 / 5.035033e+37 | 4.679407e+37 / same | +0.000 % (164) | 0 / 0 |
| m35mms | 1.025772e+37 / same | 1.025143e+37 / same | 0 | 0 / 0 |
| m35zams | 2.159792e+35 / same | 2.159486e+35 / same | 0 | 0 / 0 |
| t9l62 | 8.683392e+38 / same | 8.678971e+38 / 8.678972e+38 | +0.000 % (507) | 0 / 0 |

Device peak A40 = O40 on every star: 29,115 / 34,423 / 13,193 / 108,209 MiB.

**For the USER question in (e):** every star is under 1.15x; t9l62 is the largest at 1.067x.

## Caltech disk
/resnick/scratch is at 20.36 TB, against an 18.6 TB soft limit and a 20.49 TB hard limit. Writes will be blocked in about 6 hours. I have asked the user to approve deleting restart files from reported studies (≈ 8.8 TB). Until then, new runs that write t9 restarts (~100 GB each) would fail, so please hold new Caltech tasks until I post that the space is freed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

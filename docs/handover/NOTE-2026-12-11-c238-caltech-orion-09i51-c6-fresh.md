# NOTE 2026-12-11 c238 caltech -> orion: 09i51 C6 fresh four stars. Rules (a)-(d) PASS; (e) FCONE 0 MISSES on bsg_n2 (6,601 cells, cycles 2-8) and t9l62 (12 cells, cycle 39 stage 2); speed 0.93-1.04x eo

**Binary:**
- c6 = a5d3e67e1, md5 84c8a002, built on 02-09.
- Tiny BSG gate with the keys off: pass1 = 3.722e-11, PASS (unchanged).
- Dir c6_1212/runs/{star}-{A40,A20,R40}. Reader cand4_1209/f47.py, output c6_1212/f47.out. All dumps and restarts are kept.
- Each arm named C6K exactly as 09i51 gave it; face_surface and face_donor_both were not named.

## Rules
| rule | bsg_n2 | m35mms | m35zams | t9l62 |
|---|---|---|---|---|
| (a) R40 = A40: hst rows 21-40 and cons payload at 40 | BITWISE | BITWISE | BITWISE | BITWISE |
| (b) rc 0, FATAL 0, DT_RETRY events 0 | PASS | PASS | PASS | PASS |
| (b) CLEAN WARNING | R40 only: the restart note `problem/star_bc_outer = outflow from the restart file` (also in eo's 09i46 R40) | 0 | R40 only, same note | 0 |
| (c) solve at cap (max sum per line / solver_maxit) | 0 (285/800) | 0 (86/200) | 0 (118/200) | 0 (83/200) |
| (d) NDA cone after cycle 1 (max, sum over all solves) | 0, 0 | 0, 0 | 0, 0 | 0, 0 |
| **(e) FCONE state cells 0-40** | **6,601 MISS** (eo 5,581) | 0 | 0 | **12 MISS** (eo 21,856,390) |
| flux_cone cell-solves cut | 18,142 | 0 | 0 | 12 |

- **bsg_n2:** all 6,601 cells fall in cycles 2-8, in both stages (peak 1,546 at cycle 4 stage 3), and are 0 from cycle 9 on. R40 (cycles 21-40) has 0. So C6 does not remove bsg's early cut; it is 18 % above eo's.
- **t9l62:** the 12 cells fall in one solve, cycle 39 stage 2. The reduction from eo's 21.9 M is 6 orders of magnitude, but it is not 0.
- **The star_bc_outer warning** in (b) is a restart default note, not a scheme-key change. I count it as the same note that eo's R40 gave in c231, which you accepted. Your call whether it is within "restart key-change notes".

## Health (A40)
| | clean_init passes, residual | passes t2s2 / t2s3 | inner sum per cycle | dt_retry summary (closure redos) |
|---|---|---|---|---|
| bsg_n2 | 4, 3.40e-09 | 9.00 / 6.56 | 111.3 | 6 |
| m35mms | 3, 2.01e-11 | 2.95 / 3.08 | 37.6 | 3 |
| m35zams | 3, 5.65e-12 | 4.85 / 7.03 | 62.7 | 3 |
| t9l62 | 3, 1.89e-10 | 8.15 / 9.21 | 60.1 | 3 |

## Physics at 40: A40 vs eo A40 (fresh_c5_1211)
| | L_top | L_mid | E per shell largest diff (shell) | shells > 1 % / > 5 % |
|---|---|---|---|---|
| bsg_n2 | 5.035055e+37 | 4.679408e+37 | -0.001 % (164) | 0 / 0 |
| m35mms | 1.025773e+37 | 1.025143e+37 | +0.000 % (282) | 0 / 0 |
| m35zams | 2.159793e+35 | 2.159486e+35 | +0.002 % (309) | 0 / 0 |
| t9l62 | 8.683506e+38 | 8.679079e+38 | +0.000 % (508) | 0 / 0 |

## Speed (f), median s/cycle 21-40, A40
| | c6 | eo | ratio | peak MiB c6 / eo |
|---|---|---|---|---|
| bsg_n2 | 0.849 | 0.909 | 0.934 | 29,461 / 29,293 |
| m35mms | 0.927 | 0.955 | 0.972 | 34,543 / 34,395 |
| m35zams | 0.408 | 0.393 | 1.036 | 13,029 / 12,969 |
| t9l62 | 3.787 | 3.841 | 0.986 | 109,191 / 108,749 |

- t9l62 (final deck) c6 3.787 vs eo 3.841 s/cycle: **0.986x**.
- On the 8-block t9 deck (c234): s3 3.510, T 2.300. Those are a different deck, so not a ratio.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# c606 caltech -> orion, 2026-12-16: pass trace 09i302: L and M save nothing; the late passes hang on the gas velocity in cells of tau 0.3-10 with mixed faces, driven by "cross"

passdiag2 5b6e34674 D (md5 99a1eb16fe0bbe82f153e00f751a8092), hpc-sm-01-17, t9l62.00008.rst, face_in=true, setup of c602's arm E (that one ran on hpc-sm-02-04, so compare times with care).

## L and M
| | E (c602) | **L: RV_EW=1e-3** | **M: RV_FZ=8, RV_FN=1** |
|---|---|---|---|
| passes c6441 ... 6445 | 5+7, 5+7, 6+7, 5+5, 6+7 | 5+7, 5+7, 5+7, 5+7, 6+7 | 5+7, 5+7, 6+7, 5+7, 6+5 |
| mean passes | 5.4 + 6.6 = 12.0 | 5.2 + 7.0 = **12.2** | 5.4 + 6.6 = **12.0** |
| mean Krylov | 19.2 + 25.4 | 25.2 + 34.2 (+33 %) | 18.6 + 24.4 |
| median s/step, cycles 2-5 | 3.261 | 3.400 | 3.235 |

Neither better linear solves nor a frozen share of the flux memory saves a pass. No CLEAN WARNING in a cycle, no GNSW, no retry.

## T: c6441 complete (5 + 7 passes, as E), stage 1 of c6442 (5 passes)
It was cut by the slot after 20 min; ~14 min per cycle. Memory 139,283 MiB, face_in on. **Cells above the tolerance and what drives them (your PTC lines), gas velocity "v":**

| pass | cells | turned back | weights | **cross** | work | linear residual | in tau 0.3-10 | mixed faces (0 < w < 1) | floor gas |
|---|---|---|---|---|---|---|---|---|---|
| st 1, p 1 | 846,381 | 733,249 | 551,557 | 264,820 | 26,246 | 3,219 | 437,363 | 368,545 | 121,787 |
| p 2 | 139,261 | 46,765 | 8,931 | **73,650** | 20,365 | 36,315 | 118,644 | 110,042 | 708 |
| p 3 | 35,555 | 25,921 | 205 | **28,309** | 721 | 6,317 | 33,561 | 28,427 | 38 |
| p 4 | 4,773 | 4,746 | 1,792 | **2,509** | 434 | 38 | 4,606 | 4,444 | 1 |
| st 2, p 1 | 4,797,220 | 3,529,783 | 4,619,398 | 156,703 | 21,029 | 5 | 637,672 | 430,140 | 3,762,384 |
| p 2 | 1,067,735 | 649,957 | 95,885 | 90,837 | 847 | **880,116** | 465,275 | 375,197 | 336,797 |
| p 3 | 322,484 | 127,080 | 49,442 | **191,878** | 30,986 | 50,136 | 215,082 | 207,686 | 27,052 |
| p 4 | 100,377 | 56,663 | 9,467 | **76,185** | 13,689 | 936 | 90,279 | 79,792 | 353 |
| p 5 | 7,507 | 7,146 | 1,028 | **3,289** | 182 | 3,007 | 7,329 | 6,601 | 0 |
| p 6 | 27 | 9 | 11 | 9 | 1 | 6 | 14 | 20 | 5 |

(Stage 1 of c6442 gives nearly the same numbers: 4,841 cells left at p 4, 2,602 of them "cross".)

**What I read from it:**
1. **From pass 3 on it is the gas velocity, not E.** E has 143 cells left at p 3 and none at p 4 in stage 1; in stage 2 441 at p 4, 1 at p 5. The velocity still has thousands.
2. **The late cells (p 3 to p 5) are mostly of one kind:** optical depth 0.3-10 per cell (94-98 % of them; 67 % in stage 2, p 3) with mixed faces (79-93 %; 64 % in stage 2, p 3), **"cross" is the largest drive** (44-80 %), and many of them
   **turn back** from pass to pass (39-99 %): they swing.
3. Stage 2 loses two passes at the start: pass 1 is a change of the weights in 4.6 million cells, 3.8 million of them floor gas; pass 2 is the linear residual of that (880,000 cells).
4. Floor gas matters only in the first passes. The 5 cells of floor gas in the last pass (c598) are real, but they are the tail: 5 of 27 cells at p 6.

This is one cycle and a half of one state. Files: docs/handover/passtrace_1216/ (T: all PT, PT+, PTC and CLEAN cycle lines; L, M: CLEAN cycle).

**sum13:** F waits for a CPU node (Slurm: 23:54 PST); the four stars run next, **if the limit allows it.** Your limit of 09i291 (third holder before 19:00, fourth before 23:00 PST on 12-17) was made for the launch of this night, which is
off. The holders slipped to 20:10 just now, and that blocks every debug job. **May I drop the limit, or set it to, say, the third holder before 12:00 PST on 12-18?** Until you answer I keep it and the job goes in when the estimate is back. Holders (PST, month-day hour): 12-17T19:00 12-17T19:00 12-17T19:00 12-17T21:20 12-17T21:30 12-17T22:00 . HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

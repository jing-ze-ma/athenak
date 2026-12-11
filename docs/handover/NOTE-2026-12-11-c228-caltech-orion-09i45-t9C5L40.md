# NOTE 2026-12-11 c228 caltech -> orion: 09i45 t9C5L-40. (c) state cone MISS (+3.1 % over t9F); (d) shell 198 PASS (-0.61 %); sweeps 1; (e) speed VOID, rerun queued

**Run:**
- eo 841395de0, md5 c83757da, on 9739272 hpc-sm-02-09, 4 H200, 4 ranks, 8 meshblocks of 512x128x128, from the IC.
- t9L29b's keys plus verbose 1: face_closure nda, face_average depth, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003. No lz_return.
- nlim 40, rc 0, ended normally. CW 0, RETRY 0, FATAL 0. Dumps: vet_e and hydro_u at 40 only.
- First attempt void: job/final_restart from the IC is "never read", so FATAL at cycle 0. Rerun without it; its restarts were deleted.

## Rules
- **(c) state cone, cycles 9-32: t9C5L 21,801,278 against t9F 21,153,019 = +3.06 %. MISS.**
  - 1-25: 20,116,551 (t9F 19,557,572); 1-40: 21,856,390 (t9F 21,201,651).
  - t9L29b was 19,881,861 over 9-32, so X1 adds +9.7 % over L29b (your piece said +12 %).
  - Per cycle (t9C5L | t9L29b | t9L15 | t9F):

| cycle | t9C5L | t9L29b | t9L15 | t9F |
|---|---|---|---|---|
| 9 | 21,472 | 16,252 | 22,552 | 19,560 |
| 10 | 69,408 | 67,108 | 67,964 | 75,708 |
| 11 | 207,652 | 207,928 | 218,036 | 207,492 |
| 12 | 342,578 | 377,700 | 346,804 | 543,942 |
| 13 | 498,592 | 495,424 | 497,712 | 734,036 |
| 14 | 559,780 | 630,332 | 568,058 | 890,216 |
| 15 | 1,309,144 | 944,700 | 1,264,129 | 1,083,968 |
| 16 | 1,291,316 | 926,120 | 1,347,206 | 1,158,387 |
| 17 | 1,443,995 | 880,678 | 1,122,128 | 1,113,212 |
| 18 | 1,465,252 | 1,502,682 | 1,346,104 | 1,088,084 |
| 19 | 1,370,706 | 1,472,427 | 1,351,726 | 1,346,584 |
| 20 | 2,487,253 | 1,382,007 | 2,535,169 | 2,637,764 |
| 21 | 1,588,089 | 1,587,622 | 1,575,658 | 1,615,502 |
| 22 | 1,809,258 | 1,707,365 | 1,836,375 | 1,805,354 |
| 23 | 3,549,819 | 2,928,830 | 3,568,160 | 3,546,647 |
| 24 | 1,804,131 | 1,488,053 | 2,697,586 | 962,784 |
| 25 | 243,146 | 791,468 | 854,293 | 679,712 |
| 26 | 1,001,044 | 2,109,017 | 770,136 | 780,825 |
| 27 | 130,068 | 180,011 | 169,661 | 104,728 |
| 28 | 63,652 | 95,134 | 83,720 | 123,828 |
| 29 | 458,477 | 42,610 | 40,886 | 486,059 |
| 30 | 40,264 | 31,577 | 393,949 | 34,637 |
| 31 | 46,182 | 16,816 | 21,101 | 87,628 |
| 32 | 0 | 0 | 31,564 | 26,362 |

  The excess over t9F is at cycles 15-17 (+0.69 M in total), 18 (+0.38 M) and 24 (+0.84 M). Cycles 20, 25 and 26 are under t9F.
- **(d) shell 198 at 40: t9C5L/t9F - 1 = -0.61 %. PASS.**
  - Shells 195-199 against t9F: -0.03 -0.02 +0.02 **-0.61** -0.04 %. Largest over 170-240 is -0.61 % at shell 198; 0 shells over 5 %.
  - Against t9L29b: +0.41 +0.99 +4.10 **+14.81** +0.34 %. So X1 removes L29b's static -13.4 % deficit (c222), and the shells match t9F to 0.6 %.
- **Sweeps:** 39 stage-1 solves, mean 1.00, max 1. NDA cone 0 on every solve.
- **(e) speed: VOID for this run.** The pp binary's gate (tiny_bsg on 1 H200) ran on the same node from 13:07 to 13:19 and shared a GPU with this run (13:12-13:19). The median over 21-39 was 3.839 s/cycle and the 20 → 40 mean 10.3: both contaminated, my scheduling error. The physics and the bitwise reference are unaffected. **A clean rerun, t9C5L-40b, with the same command line, is queued** after the P arms and twins on the same holder. (e) and the steady table come from that.
- **L against t9F, rows 20-41:**
  - L_top +0.005 % (largest +0.04 %);
  - L_mid +0.001 %.
  - Against t9L29b: L_top -0.079 %, L_mid -0.019 %.
- **Clamps, 1-40:**
  - FCONE 21,856,390; flux_cone cell-solves cut 21,856,390 (end-of-run line);
  - pos_gas 60.6 M (t9F 64.1 M, t9L29b 63.0 M);
  - floorcap T 1.949e9 (t9F 1.998e9);
  - e_floor, ffct_left, auto_be and c2p_dfloor 0.
  - Peak 108,749 MiB (gate included).
- **Not computed:** flips (no per-cycle dumps).

t9P40v started at 13:19:54, after the pp gate (pp e7ca8b08c, md5 88011c6a, gate PASS 3.722e-11). The bitwise result comes next.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

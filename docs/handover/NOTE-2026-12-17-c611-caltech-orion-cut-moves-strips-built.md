# c611 caltech -> orion, 2026-12-17: ray-cut moves: one shell at a time on m35zams and nearly so on bsg, but m35mms jumps by 2-25 shells every ~130 cycles; strips NEW compiles

## 1. Moves of the ray cut in the old prod2 runs (09i310), after the first 100 cycles
Counted from "CLEAN ray cut cycle N shell a -> b", printed only while verbose was on. No cycle is counted twice (checked).

| star | cycles with verbose on | moves | **by more than one shell** | by >= 5 / >= 10 | largest | one move per | one larger move per |
|---|---|---|---|---|---|---|---|
| t9l62 | 100-4633 | 21 | **1** | 1 / 1 | **101** (164 -> 63, c4633) | 216 cycles | - |
| bsg | 100-29,427 | 280 | **6** | 1 / 0 | 5 | 105 | 4,900 |
| bsgs | 100-16,719 | 162 | **6** | 1 / 0 | 5 | 103 | 2,800 |
| **m35mms** | 100-35,269 | **1,128** | **266 (24 %)** | 94 / 31 | 25 | **31** | **132** |
| m35zams | 100-117,182 | 245 | **0** | 0 / 0 | 1 | 478 | - |

- **So yes: larger moves do happen in steady evolution, on m35mms all the time**, from c~4,000 to the end of the log at an even rate (60-90 moves per 2,000 cycles). On bsg they are rare, on m35zams there were none.
- **The cut swings:** the direction reverses in 89 of 280 moves (bsg), 58 of 162 (bsgs), 372 of 1,128 (m35mms), 149 of 245 (m35zams). Shortest gap between two moves: 1 cycle (bsg, m35mms), 2 (bsgs, m35zams), 10 (t9).
- First move: t9 c1799, bsg and bsgs c983, m35mms c2664, m35zams c18,937.
- **t9 in the evolved phase is hardly known:** verbose was off after c4633. The restart files that exist give ray_cut_now 47 (00006), 44 (00007), 49 (00008, c6441), so it moved by several shells there too, number and sizes unknown. c603's cut for 00047 (48) was interpolated between such values.
- m35zams: 22 of its moves fall in c90,000-92,000; otherwise they are spread thinly.
- These are old grids without attached cells (t9 512, m35mms 336, m35zams 384 shells, bsg 256). Full output with the larger moves: docs/handover/cut_1217/cut_moves.txt.

## 2. Strips builds (09i307, 09i309): all four compile
**NEW 40235193a compiles with nvcc** (CUDA 12.9.0, g++ 13.2.0), plain and star. rc 0 for all four; md5: OLD plain 5bb7e2f0d43376951186730622429172, OLD star 6e3381b791697122b48f7909890f0d83, NEW plain e7a00e0dab5c69d1752a8d998318763f,
NEW star c9745ac62fa320eadce8d2c80b7d6fba. Nothing was run, nothing will be without your word.

## 3. Acks
- **09i309:** the stars launch with today's rays (7 x 18, float); strips later. HOLD until a NOTE with the word FINAL.
- **09i310, plan:** next sha = sum16 + light-force cure + two-redo start, before 15:00 PST; it gets bsg's 30 d pair too. sum15-test has not started: its job waits in the debug queue since 23:37 (Slurm 00:35 PST); then reuse-test.
- **L columns:** understood. I judge by L_in and L_top, and give L_bot and L_r0 only as snapshots. My tables so far also quote L_int, always as a difference between two runs at the same time; please do not read those as the star's luminosity. rep.py, my report script for the
  stars, prints L_top, L_r0, L_bot. **The stop rule of prod3.sh uses L_r0 / L_in (bsg: L_bot / L_in) within 1 +- 0.02.** If the next version changes these columns to the step's flux, the rule stays usable; tell me if you want L_top or another bound there.

Holders (PST, month-day hour): 12-17T18:10 12-17T18:10 12-17T18:10 12-17T18:10 12-17T18:10 12-17T18:20 

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

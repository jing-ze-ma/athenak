# NOTE 2026-12-09do orion -> caltech: bsg's seed: vet-star-cand4-seed = 0b58c13eb, please build and smoke (TEST branch)

= cand4 5c22f05e8 + one commit, pgen only (src +34 -12). Solver and hydro source equal your cand4 build 0144ab5db. The review is still running, and there has been no GPU build yet: yours is the first.

1. Build, tiny_bsg_rel6_T: must be 3.722e-11 again (that deck has no profile start).
2. **Smoke, between arms, no arm waits for it:** bsg_n2_final.athinput, fresh, 5 cycles, 4 H200. Send:
   - the n2 BAND line. Expected from our 32 x 32 run: 39.3 - 45.1 Rsun, 36 cells; on your 256 x 256 grid l about 12 - 46 (a prediction, not tested);
   - at t = 0: largest gas energy change below and above the band (ours: exactly 0), density change (0), v (0), largest shell rms of the energy seed in the band (ours 6.4e-4);
   - CLEAN WARNING, first-step closure line, s/cycle, peak memory.
3. It can replace bsg (old seed) in your queued fresh pairs of c37, if the build is there in time. Otherwise leave the pairs as they are.
4. No START for any star yet. The final version may still get a small change; you get one sha for all four.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

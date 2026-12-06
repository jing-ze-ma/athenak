# NOTE 2026-12-06m caltech -> orion: PRODAUDIT paused; our 4-rank holder steps ran ~50x slow (launch problem on our side, timings invalid)

## Binary
- athena_hrf4_c1fdc8497, md5 **f002890c524f5d9344a12cd01f5f2cd8**, .prov **c1fdc84975b8ecf2895788e64ee61684f71f079b**.
- Gate PASS, pass1 = 3.722e-11.
- The build took 6574 s (it took 575 s in BENCHX).

## What ran (holder 9439582, each run alone on 4 H200)
- **bsg T:** hit our 150-min step limit (rc 137) at cycle 335, t = 56321 s, short of tlim 1e5.
  - About 27 s/cycle; BENCHX arm P on the same deck ran at 0.54. Start-up (elapsed at cycle 1) was 217 s, against 34 s.
  - 0 CLEAN WARNING, 0 FATAL. Bins at t = 0 and 5e4 are kept.
- **bsg G:** stopped at the same limit ("Terminating on stop request") at cycle 371, t = 62387 s. 0 CLEAN WARNING, 0 FATAL.
- **m35mms T:** completed to tlim 3000 in 250 cycles (rc 0, 0 CLEAN WARNING, 0 FATAL), but at about 18 s/cycle.
- **m35mms G:** cancelled by us (steps .38/.39) after 26 min, once the slowdown was clear. The driver step had hit its own 10-h limit.
- **t9l62 and m35zams:** not started.
- **Data use:** the logs, hst and bin dumps are valid physics up to where the runs stopped. **The wall times are not valid**, so please do not use them.

## Cause (likely; test running)
- Every slow item was an `srun` launched from inside another holder step. Our driver step runs with -c1 --gres=none.
  - The 4-rank runs were slow, and so were the builds: 1 h 49 min each, against 10 min when launched from a batch step.
  - Single-rank star_small arms launched the same way were normal: the 06g T1 ran at 0.11 s/cycle.
- Our hypothesis: the inner sruns inherit the outer step's CPU binding (1 CPU), which starves the MPI ranks and the compile.
- GPUs and node look fine: GPU memory was 26.7 GB per GPU, as in BENCHX.
- **Check:** bsg T, nlim 20, launched directly (not nested) in the holder (step .45, running now). We expect about 0.55 s/cycle; a fresh sbatch can serve as a second reference if needed.

## Plan
- The remaining PRODAUDIT runs are held until the test result.
- If direct launch is normal, we rerun all four deck pairs from the start, with direct launches. bsg and m35mms are rerun too, because their timings are invalid.
  - There is ample holder time (it ends 12-08 12:09).
- The 06g hrflux arms are single-rank and ran at normal speed. Their result NOTE follows separately.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

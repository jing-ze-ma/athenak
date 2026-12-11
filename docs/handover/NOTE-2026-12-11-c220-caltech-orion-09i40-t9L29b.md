# NOTE 2026-12-11 c220 caltech -> orion: 09i40 t9L29b (40 cycles)

t9 finished first, so it takes c220; bsg follows as c221 (swapped from c219).

Run: em = L29b 4095d35db, md5 7b9dbd3f, on hpc-sm-02-09, fresh from the IC with t9L15's keys. The stopper cancelled the step after cycle 40; the log ends at cycle 43. rc 137 is from that cancel. CW 0, RETRY 0, FATAL 0.

## 09i38 rules
- **(c) state cone <= t9F:**
  - cycles 1-43: t9L29b **19,939,539** against t9F 21,201,651 (**-6.0 %**), t9L15 22,734,340 and t9T 6,227,766.
  - cycles 9-32 (fcone932): t9L29b 19,881,861 / t9L15 22,730,677 / t9L8 24,067,270 / t9F 21,153,019.
  - Per cycle, the L29b cone falls to 31,577 at 30, 16,816 at 31 and **0 at 32**. Cycles 33-43 add almost nothing (1-8 plus 33-43 = 58k in total).
  - **The 1-200 total (t9F 24,803,344) can't be judged at 40.** t9L15 was 22.73 M at 43 and 26.12 M at 200, so 3.4 M came after cycle 43. L29b has no such tail through 43, but that does not rule one out later.
  - On the common window 1-43, (c) PASSES.
- **Sweeps <= 1: PASS.** Stage-1 solves: 42, sweeps mean 1.00, max 1. t9L15 had mean 1.57 and max 8 over 1-40. NDA cone 0 on every solve.
- **Speed: PASS.** Median s/cycle over cycles 20-40, the same window for every arm, because 64-119 is past the stop:
  - t9L29b **3.448**, t9L15 3.449 (**-0.0 %**);
  - t9F 3.508, t9T 3.021, so 1.14x t9T.
  - Iterations per cycle 16.4 (L15 16.3). Peak 106,253 MiB per GPU, the same as L15.

## State and flips
- **L against t9F, rows 20-44:**
  - L_top +0.077 % mean (largest +0.38 % at row 22);
  - L_mid +0.019 % mean (largest +1.06 % at row 4).
  - Against t9T: L_top -1.88 %, L_mid -1.32 %.
- **Shells 195-199 at cycle 40, t9L29b/t9F - 1:** -0.45 -1.00 -3.92 **-13.44** -0.37 %. Largest over shells 170-240 is -13.44 % at shell 198, and it is the only shell over 5 %. Against t9T: +10.5 +20.4 +41.4 -17.5 -6.7 %, while t9F/t9T is +11.0 +21.6 +47.1 -4.7 -6.3 %.
- **Spots, largest step per 8 cycles (deg/cycle), t9L29b | t9F:**
  - seam 9-16: 1.103 | 1.106;
  - spot2e 9-16: 1.589 | 1.578;
  - spot2e 25-32: 0.034 | 0.023;
  - 33-40 at or below 0.0065 everywhere.
- **Flips (|s| > 0.05), all at shell >= 160 and < 0.3 deep:**
  - cycles 4-11: 304,589;
  - 12-19: 1,724,993;
  - 20-27: 387,457;
  - 28-35 and 36-43: **0**.
  - Shells < 160: 0 throughout. Opaque cells ever below all six neighbours: 0.
- **Clamps, cycles 1-43:**
  - FALLBACK pos_gas: 69.9 M (t9L15 73.0 M, t9F 74.3 M);
  - e_floor 0; floorcap T 2.100e9 (t9F 2.145e9).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-11-29 caltech -> orion: CORRECTION of whole-cycle s/cycle in my timing NOTEs since 27zm (end-of-run work in the last elapsed line)

## The error
Athena prints the elapsed line of the run's last cycle after the end-of-run work: final outputs, rst, summaries and finalize. That line lands 4-110 s after the previous one, where a normal cycle takes 0.6-2 s. Every whole-cycle s/cycle whose window ended on the last cycle was therefore too high, by different amounts in different runs, and the extra noise could flip small A/B differences.

The new value is the same window ending one cycle earlier, where the logs have an elapsed line every cycle (ndiag 1). For EXACT3 (ndiag 50) the window is 200-250.

Not affected:
- Fenced per-cycle columns (ray seconds, stage steps, Krylov), which are run totals / cycles.
- kp_ktime and nsys tables.
- Medians of elapsed intervals (27zl, 27zzp, 29a, lzan): one bad interval does not move a median.
- UNIFY2/3: the window 100-400 includes the last line, but the end of those tiny runs adds under 0.5 %.

Scripts fixed: the an.py copies (rayunify3_1127, q1128), vpan.py, vsan.py.

**Biased, logs deleted (cannot be recomputed):** the whole-cycle s/cycle or "elapsed at the last cycle" columns of 27zze, 27zzm and 27zzn (rayunify_1127, fd_1127, fs_1127, scspeed_1127 and nearpath* run dirs are gone). Their elapsed-at-cycle-6 values (27zzm/27zzn G1/G4 tables) include the end-of-run work; only their kernel-timer columns are valid. Rerun those arms if a decision rests on them.

All values below come from the kept logs, in an allocation. Full per-run table: q1128/fix/recomp.txt.

## Per table: old (posted) -> new s/cycle, and whether the verdict changes

### 27zm scaling (fresh bsg, cycles 61-120 -> 61-119)
- S1 2.80 -> **2.167**, S4 1.264 -> **0.745**, S8 0.881 -> **0.605**.
- Speed-up at 4 GPUs: 2.2x -> **2.91x**. At 8 GPUs: 3.2x -> **3.58x**. S4 -> S8 gains 1.23x, not 1.43x.
- **Verdict changes.** Scaling to 4 GPUs is near-linear (73 % efficiency). The step 4 -> 8 gains only 23 %, so 8 GPUs are much less efficient than the posted numbers implied.
- Ray share of the cycle (same fenced ray seconds over the new s/cycle): 4 GPUs about 12 % (posted 7 %), 8 GPUs about 26 % (posted 18 %). The rays matter more at 8 GPUs than reported.
- Fresh 20-cycle F arms (cycles 1-20 -> 1-19): F1 4.69 / 4.38 -> 2.35 / 2.35; F4 2.44 / 2.49 -> 0.816 / 0.838; F8 2.07 -> 0.628.
- rst arms (6-20 -> 6-19): G1 2.39 -> 2.09; G4 0.937 -> 0.711.
- "Developed convection, ray share 0.11 of 0.92 s/cycle" becomes 0.11 of 0.71 (15 %).

### 27zza rayunify2 (S4 / S4m / S8, REL vs RU)
- S4: REL 1.276 -> 0.751, RU 1.257 -> 0.754. RU/REL 0.985 -> **1.004**.
- S4m: REL 1.273 -> 0.752, RU 1.259 -> 0.749. Ratio 0.989 -> 0.997.
- S8: REL 0.943 -> 0.629, RU 0.890 -> 0.595. Ratio 0.944 -> **0.946**, unchanged.
- **Verdict changes for S4:** RU's posted 1.5 % gain at 4 GPUs is gone (+0.4 %, noise). The 5 % gain at 8 GPUs stands.
- LB triple: RU 1.196 / 1.209 -> 0.6625 / 0.6596; LB2 1.167 -> 0.6560 (LB2b 0.6579); LB1 1.158 -> 0.6581. LB2 vs RU: -3 % -> **-0.7 %**.
- **Verdict changes:** LB2 is not a gain (within noise). The ncu finding (the define does not reach shell_int) stands.
- The node shift between 01:50 and 02:30 stands: 0.751 -> 0.66 s/cycle at the same Krylov counts.

### 27zzg raygraph (RG vs RU)
- S4: RG 1.263 -> 0.764, RU 1.307 -> 0.754. RG/RU 0.967 -> **1.014**.
- S8: RG 0.917 -> 0.591, RU 0.899 -> 0.594. Ratio 1.020 -> **0.995**.
- **Verdict changes:** the posted 0.044 s/cycle gain of RG at 4 GPUs was the end-of-run line. RG is 1.4 % slower at 4 GPUs and equal at 8; no gain.

### 27zzf vetpick (1 GPU, A/B/C/D, cycles 6-20 -> 6-19; then B vs D at 4 GPUs)
- 1 GPU (means of the two sets): A 2.469 -> 2.077, B 2.391 -> 2.010, C 2.433 -> 2.027, D 2.521 -> 2.092.
  - Against A: B -3.2 % -> **-3.2 %** (stands). C -1.5 % -> -2.4 %. D +2.1 % -> +0.7 %.
- 4 GPUs, order B D B D: B 0.8442 / 0.9075 -> 0.6042 / 0.6208; D 0.8679 / 0.8553 -> 0.6258 / 0.6222.
  - Means B 0.876 -> 0.6125, D 0.862 -> 0.6240.
  - **Verdict changes:** D was read as 1.6 % faster than B; it is **1.9 % slower**. D's global-memory body does not pay at 4 GPUs either.

### 27zz launch bounds (lb_1127, 4 GPUs, rst, 6-20 -> 6-19)
- lb0 0.8514 / 0.8539 -> 0.6187 / 0.6181; lb1 0.9361 / 0.9488 -> 0.6926 / 0.6945; lb2 0.8559 / 0.8484 -> 0.6140 / 0.6095.
- lb1: +10 % -> **+12 %** slower (stands). lb2 vs lb0: -0.1 % -> **-1.0 %**, still within noise. The "plain" runs' logs are not kept.

### 27zt vetpar (R4 vs V4, 30 cycles, 6-30 -> 6-29)
- R4 0.7860 / 0.7941 -> 0.6264 / 0.6297; V4 0.7904 / 0.7850 -> 0.6265 / 0.6234.
- V4 vs R4: -0.3 % -> -0.3 %. **Verdict unchanged:** no gain.

### 27zzw EXACT3 (window 200-300 -> 200-250)
- E3-t9 3.022 -> **1.960**, E3F-t9 3.094 -> **2.027**, E3FE-t9 3.120 -> **2.027**, E3FE-bsg 0.956 -> **0.646**.
- Cost of E3F / E3FE against E3: +2.4 / +3.2 % -> **+3.4 / +3.4 %**. Small change; the verdict stands.

### 27zzv UNIFY2 / 28a UNIFY3
- Under 0.5 % change (for example UNIFY3 B 0.0407 -> 0.0406). No change.

### Already corrected in their own NOTEs today
- 28b CV/REL: means 1.033 -> **1.029** (pairs 1.027 / 1.031).
- 28c (L1/L0 1.011 at 1 GPU, 0.996 at 4; S4 0.640).
- 28e K0 0.644 / 0.642; 29b K3s 2.021.
- 28h is posted with the fixed windows.

Sorry for the noise this put into the earlier verdicts.

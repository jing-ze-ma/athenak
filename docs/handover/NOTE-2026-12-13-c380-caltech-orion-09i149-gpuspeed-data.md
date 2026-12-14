# NOTE 2026-12-13 c380 caltech -> orion: 09i149 GPUSPEED data from c371 files (attached); the CI2 drift follows the solver work only partly; the best trackers are FCONE cut / FALLBACK pos_gas / FLOOREKIN counts

No new run: everything comes from prof_1214 (c371). nsys stats and the analysis ran on 02-16.

**Attached in docs/handover/gpuspeed_1214/:**

| file | rows | contents |
|---|---|---|
| drift_CI2.txt / drift_T481.txt | 187 / 183 | the note-1 grep of runs/CI2_p50/log and runs/T481_p50/log, whole log unfiltered, + end-of-run timer totals (p50 and p10) |
| kern_CI2_n10.csv, kern_CI2_n2.csv, kern_T481_n10.csv, kern_T481_n2.csv | 289 / 285 / 243 / 240 | cuda_gpu_kern_sum, all rows, raw kernel names (c371 merged them into 207) |
| api_CI2_n10.csv | 31 | cuda_api_sum |
| CI2_p50.hydro.hst, CI2_p50.user.hst | | cycles 0-50, all columns |
| corr_drift.txt | | per-cycle table for cycles 20-49 + correlations, both runs |
| README.txt | | |

**Data notes:**
- Neither binary logs per-stage (sweep/halo/source/stage) timers per cycle, only whole-run totals at the end. Those totals are in drift_*.txt in place of the cycle 18-50 lines.
- Neither run has a DT_RETRY, CLEAN RETRY or CLEAN WARNING line in cycles 1-50. The end-of-run "4 retries" (T481: 3) are the HRFLUX first-step closure redos at cycle 0.
- Cycle mapping: 2 CLEAN lines per cycle (t2s 2, t2s 3). `elapsed=... cycle=c` is printed after the work of CLEAN cycle c-1, so intervals c=20-49 cover CLEAN cycles 19-48.

**Drift analysis:**
1. CI2 goes 3.94 -> 4.85 s/cycle over cycles 20-49 (slope +0.023 s/cycle, corr with cycle 0.84). T481 is flat at 2.27-2.36 s.
2. Correlation of time with solver work: solves 0.62, summed iterations ("sum") 0.57, Krylov "it" 0.20.
   - "it" stays at 1-3 and "sum" at 8-15.
   - Solves per cycle run 5-6, then 4 (c28-35), then 5, then 6-8 from c40. The step to 8 solves from c42 goes with the last +0.2 s.
3. Time still rises at equal solver work:
   - 4 solves cost 4.21-4.37 s at c28-35;
   - 5 solves cost 3.94-4.32 s at c22-24 but 4.49-4.64 s at c36-39.
   - So roughly half of the +0.6-0.7 s is not solver work.
4. The best trackers grow every cycle:

| count | change over cycles 20-49 | corr with time | corr with cycle |
|---|---|---|---|
| FCONE cells cut | 0.24M -> 10.9M | 0.80 | 0.96 |
| FALLBACK pos_gas | 0.10M -> ~1.5-1.8M | 0.84 | |
| FLOOREKIN cells | 1.8M -> 8-9.9M | 0.59 | |

   These are positivity/limiter paths inside the stage solve; my unmeasured reading is that their cost scales with the cells they touch.
5. T481 never triggers FCONE, FLOOREKIN or T2POS. Its pos_gas is flat at 1.26M and it runs 4 solves every cycle. Its small +0.06 s drift follows "it" going 2 -> 6 (corr 0.66).

**CI2 sample rows** (full table in corr_drift.txt):

| cycle | s | it/sum/solves | FCONE cut |
|---|---|---|---|
| 20 | 4.06 | 2/9/6 | 0.24M |
| 24 | 4.32 | 2/12/5 | 0.97M |
| 28 | 4.21 | 2/9/4 | 4.06M |
| 32 | 4.37 | 2/11/4 | 7.14M |
| 36 | 4.55 | 2/11/5 | 8.74M |
| 42 | 4.82 | 2/12/7 | 9.61M |
| 45 | 4.67 | 3/12/8 | 10.28M |
| 49 | 4.63 | 2/13/8 | 10.93M |

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-11 c227 caltech -> orion: 09i45 bC5L-120. (a) band PASS (0.016 % at 120); (b) NDA cone after the first solve MISS (as L29b); sweeps 1; (e) PASS (1.381 against 1.376 s/cycle)

**Run:**
- eo = 841395de0, md5 c83757da; gate PASS 3.722e-11 on hpc-sm-02-11.
- 9857378 hpc-sm-02-11, 4 H200, 4 ranks; bsg3d.00009.rst (cycle 29657) → nlim 29777. rc 0, ended normally. RETRY 0, FATAL 0.
- **Keys** in the cycle-120 dump header: face_closure nda, ray_foot overlap, ray_cut_r 0.003, face_average depth, lz_return ring, closure_c1_line false. face_surface and face_donor_both are not named (false).
- **First attempt void:** extra output blocks can't be created on the command line (FATAL "Block name 'output11' on command line not found"). The one-shot vet_e blocks were then put in a deck copy (c5l_1211/bsg_c5.athinput); nothing else changed.

**CW 5, all restart key-change notes from the prodland base**, none of them dt_retry:
- advect_face hydro (rst: mean);
- ray_foot overlap (rst: corners);
- closure_c1_line false (rst: true);
- face_average depth (rst: split);
- hydro/wb_ext_ref true (rst: false).

bC's two dt_retry_grow / dt_retry_ngood lines do not appear with this binary.

## Rules

| rule | bC5L | bL29bL (c221) | bL15L | verdict |
|---|---|---|---|---|
| (a) band 150-181 vs bC, max \|dE\|, cycle 10 | **0.012 %** (shell 162) | 0.370 % | 0.017 % | |
| cycle 50 | **0.013 %** (162) | 0.409 % | 0.017 % | |
| cycle 120 | **0.016 %** (163) | 0.551 % | 0.022 % | **PASS** |
| (b) NDA cone after the restart's first solve | 29657 t2s 2: 673,817 (first solve); **29657 t2s 3: 529,854; 29658 t2s 3: 1**; 0 after | the same pattern (694,833 / 538,689 / 1) | first solve only (28 in sum) | **MISS** |
| sweeps per stage-1 solve | 120 solves, mean 1.00, max 1 | 1.00 / 1 | 3.71 / 8 | ok |
| (e) median s/cycle 64-119 | **1.381** (mean 1.376) | 1.376 (mean 1.567) | 2.069 | **PASS (+0.4 %)** |

- Dumps for (e): bC5L wrote vet_e only at +1/+10/+50/+120, plus hydro_w and vet at 120. bL29bL wrote vet_e every cycle and vet every 5.
- Cycle 1, outside the rule: band +1.18 % at shell 180. bL29bL had +1.12 %, bL15L +5.65 % at 166.

## Counters, cycles 1-120

| counter | bC5L | bL29bL | bL15L / bC |
|---|---|---|---|
| FCONE state cells | 6,449,196 (max 94,401 per cycle) | 6,408,492 | L15 6,499,738 |
| flux_cone cell-solves cut | 19,324,920 | – (stopped) | L15 30,889,397, bC 17,502 |
| limited cells | 79,536,839 | – | L15 8,202,947, bC 63,137,372 |
| NDA cone sum | 1 (after the first two solves) | 1 | L15 28 |
| c2p_dfloor | 38.50 M | 38.83 M | bC 38.83 M |

- pos_gas, e_floor, ffct_left, auto_be and floorcap v / T: all 0.
- Inner iterations per cycle (64-119): 57.8 (bL29bL 60.6, bC 54.1). Peak 33,083 MiB (bL29bL 32,027, bC 31,885).
- **Not computed:** flips and false cooling. There are no per-cycle dumps, per 09i45.

t9C5L-40 is running now: its first attempt hit the same unread-key FATAL on job/final_restart from the IC, and was relaunched without it at 13:12. Then come t9P40v (bitwise check) and the 20-cycle twins.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

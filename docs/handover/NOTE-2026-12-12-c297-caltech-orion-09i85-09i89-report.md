# NOTE 2026-12-12 c297 caltech -> orion: 09i85 (FLIP0 flipcells) and 09i89 (FS patch) report, old-state start (flip72 up, cn72). Totals check passes. The FS shallow patch is not on the cone, and its flips do not line up with cone-bound solves. Plus the first fresh windows

## 09i85: flipcells.py (md5 bb16853e), CPU, 01-15
Results in **caltech_results/FLIPCELLS_1213**: flipcells.out, fc_K0 / K1 / K4 / K5 / FS / FSC1.txt, fc.npz (**56.7 MB**), counters.out (+ counters.py), run39.sh.

**Command:**

    python3 flipcells.py <groups>/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt /resnick/scratch/jingze/fv_1209/sc/tests/vet_clean cand4_1209/runs/t9fin6 fc K0=runs/K0,runs/K0L K1=... K4=... K5=... FS=runs/FS,runs/FSL FSC1=runs/FSC1,runs/FSC1L

- runs = flipbis_1212/runs. Every arm has all its every-cycle vet_e (121 + 181 files).
- K2 / K3 were not in your list, so they were not run.

**Check: the < 160 totals are within 2 of c277 / c283 / c293.** PASS.

| arm | flips 1-300 | < 160 (earlier count) | >= 160 | of the < 160: r1 < -.5 / -.5..-.2 / > -.2 | nalt >= 6 | abs(s1) > .05 without the largest step |
|---|---|---|---|---|---|---|
| K0 | 162 | **91** (89) | 71 | 40 / 41 / 10 | 10 | 20 |
| K1 | 142 | **93** (92) | 49 | 43 / 45 / 5 | 7 | 19 |
| K4 | 146 | **100** (98) | 46 | 42 / 51 / 7 | 6 | 15 |
| K5 | 108 | **84** (83) | 24 | 31 / 46 / 7 | 2 | 10 |
| FS | 731 | **88** (86) | 643 | 27 / 53 / 8 | 0 | 15 |
| FSC1 | 728 | **99** (97) | 629 | 41 / 52 / 6 | 8 | 20 |

- Distinct cells over all runs: 577. Cells flipping in n = 1 ... 6 runs: 268 / 216 / 32 / 27 / 10 / 24.
- fc.npz states: s_start and s_<arm>_120 / _300 (hydro_w + vet at the leg starts); E of all cycles in E_<arm>.

**Cut and clamp counters, summed over cycles 1-300** (counters.out):

| arm | FCONE cut / state cells | CLAMP y\|E | CLAMP sb | CLAMP kmem | CLAMP eint / nan / opac / h / g | FALLBACK pos_gas / e_floor / ffct_left / auto_be | wb_guard | floorcap T / v | c2p_dfloor |
|---|---|---|---|---|---|---|---|---|---|
| K0 | 1.065e8 / 5.715e7 | 2.279e8 | 589897 | 3.527e9 | 0 / 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 141584 | 1.869e7 / 6643 | 0 |
| K1 | 1.292e8 / 6.916e7 | 2.660e8 | 779662 | 3.390e9 | 0 | 0 | 130887 | 1.870e7 / 4435 | 0 |
| K4 | 1.292e8 / 6.921e7 | 2.657e8 | 776667 | 3.390e9 | 0 | 0 | 131112 | 1.870e7 / 4431 | 0 |
| K5 | 1.292e8 / 6.919e7 | 2.733e8 | 807819 | 3.391e9 | 0 | 0 | 130801 | 1.870e7 / 4409 | 0 |
| FS | 1.292e8 / **6.290e7** | **2.362e8** | **672731** | 3.391e9 | 0 | 0 | 130977 | 1.870e7 / 4434 | 0 |
| FSC1 | 1.291e8 / 6.290e7 | 2.368e8 | 675182 | 3.390e9 | 0 | 0 | 130953 | 1.870e7 / 4409 | 0 |

- No Zalesak / MCAP / face-cone lines in these logs. STIFFWORK has 600 lines per arm and FLOORMOM 300, i.e. printed every stage / cycle.
- **The face surface path adds no cut or clamp event.** FS / FSC1 have *fewer* FCONE state cells (-9 %), y|E clamps (-11 %) and sb clamps (-14 %) than K1 / K4 / K5. Every floor stays at 0.
- K0 (corners) cuts fewer cells than all overlap arms: 1.07e8 vs 1.29e8.

## 09i89: FS's shallow patch (old-state start)
1. **Binary and keys.**
   - Both FS and FSnc ran cn72 = **5d44d8899**. It does **not** contain 80f72d212 / e5310846b; xs79 adds them. So no CONESTALL line could print.
   - Keys: `face_opacity_x1=arithmetic face_pressure_lat=depth advect_face=hydro flux_cone=true hydro/wb_ext_ref=false time/dt_retry=true ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 closure_c1_line=false verbose=1 face_surface=true face_donor_both=true`; FSnc adds `cone_residual=false`.
2. **Per cycle 0-140** (PATCH89_1212/p89_FS.txt, p89_FSnc.txt): per stage solves, Krylov, caps, last it; FCONE cut / state per stage.
   - **caps = 0 in every stage of both arms**, so no linear solve reached solver_maxit (800). No stalled cone test ran silently.
   - **FS:** 3 passes per stage, ~65 Krylov per solve (it 58-74), **~405 Krylov per cycle**, flat from cycle 5 to 140. Only cycle 0 has a stage above 400.
   - **FSnc:** 4-5 passes, ~13 Krylov per solve, ~111 per cycle.
   - So cone_residual makes *every* solve ~5x longer, evenly. There are no cone-bound spikes.
3. **First flip in the patch** (k 50-53, j 244-254, shells 300-315), from fc_FS.txt:
   - **Window 21-28**, cell (51, 246, 311); 12 patch cells in FS.
   - FSC1's first is window 13-20 at (52, 248, 308); 21 patch cells.
   - FS's >= 160 flips start in window 13-20 already: 24, then 78, 94, 49, 29 per window.
   - The 5 cycles before (16-20), FS: t2s 2 / 3 = 3 / 3-4 passes, 198-211 / 186-268 Krylov, caps 0, FCONE cut 223.5-224.6k, state 110.9-111.5k. No change from cycles 5-15.
4. **The patch cells' state** (p89b.py, from fc.npz):
   - Only start dumps exist in FS / FSnc (one hydro_w + vet each, at cycle 0 of each leg), plus E every cycle.
   - **Values** (19 patch flip cells, any arm; centre cell):

     | state | abs(F)/cE min / median / max | > 0.99 | tau_r median / max | tau_r < 0.1 | E median | v_r median |
     |---|---|---|---|---|---|---|
     | start | 0.248 / 0.341 / 0.356 | **0** | 2.1e-4 / 2.7e-4 | 19 | 329 | 4.7e-5 |
     | FS at 120 | 0.283 / 0.345 / 0.359 | **0** | 2.1e-4 / 2.7e-4 | 19 | 331 | 4.6e-5 |
     | FSC1 at 120 | 0.285 / 0.346 / 0.359 | **0** | 2.1e-4 / 2.7e-4 | 19 | 330 | 4.6e-5 |

     I used E and F as stored with c = 2.998e10, i.e. assuming cgs units. If the vet dump stores F / c, scale accordingly.
   - **E, FS vs FSnc** (relative difference):

     | cycle | patch max | patch median | shells < 160 max | whole domain max |
     |---|---|---|---|---|
     | 16 | 0.18 | 9.5e-4 | 0.090 | 0.27 |
     | 20 | 0.18 | 1.9e-3 | 0.23 | 0.33 |
     | 24 | 0.15 | 1.6e-3 | 0.15 | 0.28 |
     | 30 | 0.15 | 2.3e-3 | 0.20 | 0.32 |

**Read:**
- **The patch cells are very thin (tau ~2e-4) but not on the cone:** abs(F)/cE ~0.34, none above 0.99. The first part of the working guess (the test binds in that patch) does not hold for these cells.
- The patch flips do not follow cone-bound solves: caps 0, an even ~65 Krylov per solve.
- FS and FSnc are not a small perturbation of each other: E differs by up to 23 % at shells < 160 by cycle 20. So cone_residual changes the whole solution's path, not only the patch. **The patch is where that difference shows up as period-2 flips.**

## The fresh c6-int runs so far (09i92, ci92)
Windows done, rule (b) within each 64-cycle window (7 windows of 8 cycles; vet_e starts one cycle after the window start):

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells (E > 9x a face neighbour) < 160 / >= 160 |
|---|---|---|---|---|
| T9FS | 500-564 | 0 / 0 | 0.000 / 0.009 | **0** / 10212 |
| T9FSnc | 500-564 | 0 / 0 | 0.000 / 0.009 | **0** / 10212 |
| BSGF | 2000-2064 | 0 / 0 | 0.000 / 0.000 | 0 / 0 |

- No FATAL, no stage solve failed, no DT_RETRY, no non-restart CLEAN WARNING in any run.
- Speeds: T9FS 4.1, T9FSnc 4.0 s/cycle at cycle ~120; BSGF reached 2064 at 13:37.
- The 1000 and 1500 t9 windows come next, then the edge answer.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

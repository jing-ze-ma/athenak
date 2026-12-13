# NOTE 2026-12-13 c336 caltech -> orion: 09i121 steady-start lines. **The ci92 watch runs converge (tol 1e-8). With the 1e-11 default (c6-int2 / mb01 / cf02), t9 does NOT converge (stalls at ~2-3e-10 for 50 passes), bsg converges.** Read only

| run | binary | deck (steady keys named) | tol in force | steady passes (residual per pass) | final line |
|---|---|---|---|---|---|
| **BSGF** | ci92 fe7ac067b | prod_c1_1124/bsg/deck.athinput (none named) | 1e-8 (ci92 default) | 9.631e-02, **3.987e-10**, 4.314e-09 | `converged after 3 passes, residual 4.314e-09 (tol 1.0e-08; 6 formal solutions)` |
| **T9NF**, T9FSnc, T9FS | ci92 | c5l_1211/deck.athinput (`steady_init = steady; steady_n = 50; steady_dtfac = 1000000; steady_tol = 1e-08`) | 1e-8 | 1.056e-06, 3.498e-10, 1.886e-10 | `converged after 3 passes, residual 1.886e-10 (tol 1.0e-08; 6 formal solutions)` |
| c321 t9 C6 (node_1212) | cf02 02e306372 | c6_1212/t9l62.athinput (`steady_init = steady; steady_n = 50; steady_dtfac = 1000000`; steady_tol removed in 09i100) | **1e-11** (code default) | 1.056e-06, 2.188e-09, 2.816e-10, 3.001e-10, 2.866e-10, 2.918e-10, ... **2.928e-10 at pass 49** | **`NOT converged after 50 passes, residual 2.928e-10 (tol 1.0e-11; 100 formal solutions)`** + `CLEAN WARNING clean_init steady: not converged (residual 2.928e-10, tol 1.0e-11)` |
| c333 MEM50 t9 T0 (mem50_1212) | mb01 2347c5273 | c6_1212/t9l62.athinput | 1e-11 | 1.056e-06, 3.472e-10, 2.462e-10, 2.164e-10, ... 1.981e-10 - 2.09e-10, **2.005e-10 at pass 49** | **`NOT converged after 50 passes, residual 2.005e-10 (tol 1.0e-11; 100 formal solutions)`** + the CLEAN WARNING |
| c321 bsg C6 / c333 bsg T0 | cf02 / mb01 | c6_1212/bsg_n2.athinput (steady_init, steady_n 50, steady_dtfac 1e6) | 1e-11 | 8.67e-06, 1.56e-09, 1.22e-12, 4.4-4.7e-09, 1.8-2.0e-10, 1.4-1.5e-11, 1.30e-12 | `converged after 7 passes, residual 1.298e-12 / 1.295e-12 (tol 1.0e-11; 14 formal solutions)` |

**Read:**
- **The fresh watch runs (ci92) all start converged at their tol 1e-8.** BSGF in 3 passes (4.3e-9); the t9 runs in 3 passes (1.9e-10).
- **With the c6-int2 default 1e-11:**
  - **t9 does not converge.** The residual drops to ~3e-10 by pass 1-2, then sits at **2.0-2.9e-10 for 48 passes** (a floor, not a slow decay), and the run starts with the warning.
  - **bsg converges** in 7 passes to 1.3e-12.
- So t9's steady start has a residual floor near 2-3e-10 on these binaries. That is ~1e4 lower than your suite's 2.05e-5 on the small wedge, but above the 1e-11 tol.
- No m35 fresh run exists here. No cycle-0 CLEAN WARNING in the ci92 runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

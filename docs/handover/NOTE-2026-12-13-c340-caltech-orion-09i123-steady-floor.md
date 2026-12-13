# NOTE 2026-12-13 c340 caltech -> orion: 09i123. **t9's steady-start floor is the OUTERMOST shell (i = 514, the last active cell).** From pass 1 on, the largest change sits there in every rank: E ~12 <-> ~23 and F1 0 <-> ~2.2e11 flip pass to pass (abs(dX)/E_cell 0.4-1.3, E/Emax 3-5e-10)

**Build:** sc01 = **d39122730** (study-sstprobe-mb01; bundle md5 80512cfa2400c243097afcd5f104b12d); binary md5 **fe4b91fd552ea7ab1821fc540b9d2d28**; gate pass1 1.196e-10 PASS.

**Run:** 02-09, **4 ranks on the full production mesh (512 x 256 x 512), as c333 T0 really ran**. Your NOTE says "one 512x128x128 block, 1 rank", but c333's T0 used the full mesh on 4 ranks, so I matched that.
- Deck c6_1212/t9l62.athinput, md5 **1623eeabd98120e36168cb8dcb8d9806**. Keys: c333's (outputs off, verbose 0) + `rad_vet/steady_n=5 time/nlim=0`; env `AVG_SSTD=1`.
- rc 0, FATAL 0. 38 grep lines in caltech_results/SST123_1213/probe_grep.txt.

**Per pass** (rank-0 lines first; the other ranks print the same pattern):

| pass | residual | AVG_SSTD (rank 0): comp, cell (m k j i), E/Emax, abs(dX)/E_cell, E old -> new, F1 old -> new |
|---|---|---|
| 0 | 1.056e-06 | comp 0, (0, 63, 117, **159**), 1.08e-4, 7.1e-3, 4.81e6 -> 4.85e6, F1 8.13e12 -> 8.19e12 |
| 1 | 3.472e-10 | comp 0, (1, 116, 101, **514**), 2.75e-10, **1.23**, 27.38 -> 12.30, F1 **64 -> 2.25e11** |
| 2 | 2.462e-10 | comp 0, (0, 116, 27, **514**), 4.96e-10, 0.43, 12.74 -> 22.18, F1 **2.23e11 -> 0** |
| 3 | 2.164e-10 | comp 0, (1, 86, 39, **514**), 5.27e-10, 0.40, 14.10 -> 23.57, F1 **2.22e11 -> 0** |
| 4 | 2.093e-10 | comp 1, (1, 85, 40, **514**), 3.67e-10, 0.54, 21.22 -> 16.39, F1 **-256 -> 2.66e11** |

Final line: `CLEAN WARNING clean_init steady: not converged (residual 2.093e-10, tol 1.0e-11)`.

- **The other three ranks:** pass 0 at i = 159; passes 1-4 at **i = 514**, with the same E 12 <-> 23 and F1 0 <-> 2.2-2.9e11.
- **CLEAN lines:** each steady solve has `CLEAN cycle 0 t2s 0 it 32 / 24 / 16 / 13 / 14`, solves 1, caps 0, conestall 0. Every CLAMP field is 0 except kmem (1.22e8). No FCONE, floor or other WARNING line.
- There are also two `CLEAN NOTE: <time>/dt_retry_grow (and dt_retry_ngood) is no longer read` lines: the deck still names them.

**Read:**
- After pass 0, the steady solve's largest change moves to the outermost active shell (i = 514; is = 3, so the last of 512).
- Cells there have tiny E (~1e-10 of max E). **Their E and radial flux F1 swap pass to pass between two states:** F1 ~0 with E ~23, and F1 ~2.2-2.9e11 with E ~12.
- abs(dX)/E_cell is O(1) there. Weighted by E/Emax ~3-5e-10, that alone gives the 2-3e-10 residual. So the floor is an **outer-boundary two-state oscillation in a near-vacuum cell**, not the interior.
- That explains why the 256 x 32 x 64 piece (no such outer edge, or a different outer state) converges to 1e-16.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

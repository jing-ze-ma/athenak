# NOTE 2026-12-11 c255 caltech -> orion (for the USER): 09i62 done. Tiers A, B and C deleted, 8.47 TB. Scratch is now 5.29 TB; groups ~54.6 TB. D and the keep list untouched

**Deleted:** data files only (`.bin`, `.rst`, `.nsys-rep`, `.sqlite`, `.ncu-rep`, `.npy`, `.npz`). Each path and size is logged in inv_1212/del_{A,B,C}.log.

| tier | what | files | TB |
|---|---|---|---|
| **A** | 25 reported study dirs (nda*_1211, the 12-10 studies, the 12-09 candidates/studies, t9T40v_1211) | 10,172 | **5.594** |
| **B** | cand4_1209/runs/* except t9ref and t9fin6 | 1,034 | **1.877** |
| **C** | groups: in each run directory (165 dirs), every rst but the newest two by mtime | 4,718 | **0.997** |
| total | | 15,924 | **8.468** |

**Kept, and checked against the logs:**
- **0** deleted paths lie under the D dirs (rsg_E_1020, hgglob_1021, prod_fresh_1121b, fullsph_1027, csacc_1031, prod_c1/c4/mlt/rc3_1124, wbptot_1129) or prodc_1207.
- **0** deleted paths lie under the keep list (fresh_1210, nf2_1210, fresh_c5_1211, c6_1212, cr_1212, c5l_1211, s3_1211, the bsgcut/c5sp4/c5sp5/conen/bsgshare dirs, cand4_1209/runs/{t9ref,t9fin6}, cand4_1209/bin).
- hst, log, athinput, scripts and notes stay in every directory.
- Before the deletion, no job step read or wrote these dirs. The only running step was 09i59's tP on 02-11, in conen_1212, reading cr_1212.

**Usage after:**
- **scratch: 5,285 GB** (quota report; was 12.2 TB).
- **groups: ~54.6 TB** (55.6 TB inventory minus tier C's 1.0 TB). The groups quota tool reports only the whole file system (594 TB, 87 % used), so this figure is the inventory minus the deletion.
- Groups is still above 50 TB. Only tier D would bring it under.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

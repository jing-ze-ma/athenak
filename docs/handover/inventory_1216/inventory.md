# Disk inventory of /resnick/scratch/jingze (09i278, 09i279): scan of 2026-12-16 16:27-16:32 PST. Nothing was deleted, moved or changed

GB = 1e9 bytes of disk blocks, hard links counted once. This reproduces the quota report exactly (16,621 GiB).

## 1. Totals

| | scratch |
|---|---|
| used | 16,621 GiB = **17,847 GB**, 992 k entries |
| soft quota | 18,627 GiB = 20,001 GB (files 25 M) |
| hard quota | 20,490 GiB = 22,001 GB (files 30 M) |
| free to soft / to hard | **2154 GB** / 4154 GB |

| category | GB | meaning |
|---|---|---|
| **A** | **5156** | can be made again, reported, no keep instruction found |
| **A\*** | **5218** | same kind, but on the keep list of 09i62 (12-12, approved by the USER) or kept by 09i76/09i90. Needs that keep to be lifted |
| **B** | **5682** | old production and long runs; 5137 GB are freed if the keep sets of section 3 stay |
| **C** | **1790** | keep |

**Groups space:** the size of /resnick/groups/carnegie_poc/jingze is **not measured today**: the listing was too slow (5.8 M entries after 22 min, 82 of 860 top directories) and I stopped my scan job. Last known size: ~54.6 TB (c255, 12-11). `hpcquota` now: the whole group carnegie_poc uses 562.31 of 650 TB; there is no quota figure per user. The tables and the t9 column that the decks use there are present. inv_1216/group.tsv is that unfinished list; do not use it.

### Purge
- **Rule (site documentation, read today):** "Files not accessed in 14 days are automatically purged", and changing time stamps to avoid it is prohibited. No schedule or exception list is published. Scratch has no snapshots.
- **Next date: not confirmed.** The oldest data is from 12-08 11:00, so by the written rule the first files go on **2026-12-22**. Nothing on scratch is older than 9 days, apart from 11 small page files in `pages_prod2_1214` whose copied time stamp is 11-24/25.
- **What I see:** directories of 09-25 to 09-29 lost their files at ~00:00 UTC on 10-26 to 10-30, again on 11-26 to 11-30. This looks like a daily job with a limit of about 30 days, not 14. This is an inference from directory times; do not rely on it.
- **Reading does not help here.** Of 880 k files only 22 have an access time later than the write time; `rhs_1215/t9l62.00008.rst` was read many times and still shows its write time. So count the 14 days **from the write**.
- **Important directories that reach 14 days first:**

| day | what |
|---|---|
| 12-22 | `rd_1208/src` (git store of prod2_1214/src, see section 4), first half of `prodc_1207` bins, `wt_notes_scr` (also on GitHub) |
| 12-23 | `cand4_1209` (old binaries in bin/, t9fin6, t9ref), rest of `prodc_1207` |
| 12-28 | `prod2_1214` (bins for 09i279, src), `rhs_1215/t9l62.00008.rst` |
| 12-30 | `prod_1216` (IC files), `dbg_1216`, newest binaries |
| 14 days after each write | the output of the four stars itself |

## 2. A: can be made again

Only `.bin`, `.rst`, `build*` trees and raw profiler files are counted. **hst, logs, decks, scripts, reports and sources in these directories are C and stay.**

| path | GB | rst | bins | hst+logs | builds+other | last write | what |
|---|---|---|---|---|---|---|---|
| `flipbis_1212` | 2291.4 | 773.8 | 1517.6 | 0.0 | 0.0 | 12-12 11:46 | flip arms K0-K5, FS, FSnc, FSC1 (09i81), binary cn72 5d44d8899; t9 from the perturbed old state flip72 up |
| `flip72_1212` | 505.9 | 0.0 | 505.9 | 0.0 | 0.0 | 12-12 06:58 | flip arms F, Fn, T (09i72/76), ln74 6101fc7da, cn72 5d44d8899, ot510 510d9111c; t9 |
| `flip_1212` | 444.7 | 0.0 | 444.7 | 0.0 | 0.0 | 12-12 03:19 | flip arms T0, T16, F16 (09i67/71), fc67 0ac87b57a; t9 |
| `t9fresh_1214` | 352.8 | 297.9 | 54.2 | 0.0 | 0.7 | 12-14 05:04 | fresh t9 runs base (5000 cycles) and B1L (4000), 43152fea2; windows posted c393-c422 |
| `gpuspeed_1214` | 341.4 | 0.0 | 339.6 | 0.0 | 1.8 | 12-13 22:47 | GPU speed arms (09i151/156, c392), gs1 3397cf81a, gs2 3b9270fb5; t9 bins + ncu raw |
| `prof_1214` | 301.0 | 164.5 | 135.6 | 0.0 | 1.0 | 12-13 18:55 | profile arms T481 481c7f1e3 / CI2 919bb5d11; t9; an.py is used by other tests and stays |
| `full240_1216` | 135.8 | 42.2 | 93.7 | 0.0 | 0.0 | 12-16 10:18 | full-size starts of bsg and t9, a03b6bd19 (c534-c544); bsg_in rst 00001 is INCOMPLETE; decks, ic and scripts stay |
| `layt9_1214` | 123.9 | 109.6 | 14.4 | 0.0 | 0.0 | 12-13 18:13 | t9 layout test (09i143), 919bb5d11 |
| `rhs_1215` | 66.6 | 0.0 | 62.0 | 0.0 | 4.6 | 12-15 22:18 | RhsFaces arms (09i224, c510-c518), d11374445 / 44dd65fa8: runs/*.bin and build trees only |
| `scsw_1212` | 54.2 | 0.0 | 53.7 | 0.0 | 0.5 | 12-11 22:45 | scheme switch timing arms, t9 |
| `nsys_1211` | 53.4 | 0.0 | 52.9 | 0.0 | 0.6 | 12-11 16:38 | nsys profiles of t9, s3 |
| 72 smaller directories together | 484.9 | 46.5 | 338.8 | 0.0 | 99.6 | | see list below |

Smaller ones (GB): thinoff_1213 47.7, floor_1212 42.8, consist_1215 40.8, fv_1209 36.5, onebuild_1214 32.6, fsarm_1212 30.7, gate_1214 21.3, patch114_1212 20.5, m35conv_1216 18.3, stall_1212 18.3, dbg_1216 16.9, scfp32_1214 14.6, bsgic_1215 13.8, speed7_1212 11.6, frst229_1216 9.6, m35ic_1215 9.3, nsys_1212 7.6, c2sweepA_1212 7.2, bsg209R_1215 6.9, c2sweep_1212 4.8, ic2_1209 4.7, bub_1215 4.4, speedc6_1212 4.3, lb_1214 3.8, box122_1213 3.2, bub3d_1215 2.9, scspeed_1211b 2.8, idlecut_1209 2.7, gpuprof_1209 2.5, c6ot_1212 2.4, sym2_1209 2.3, ovspeed_1214 2.0, cone_1209 1.9, spd3_1214 1.7, bub2_1215 1.7, mt_1208 1.7, rb_1208 1.7, rd2_1208 1.7, rayf32_1214 1.4, uni223_1215 1.4, final_1209 1.4, rstsize_1209 1.4, c6cost_1214 1.4, linwave_1214 1.3, scspeed_1211 0.8, trunkgap_1214 0.8, mggf_1215 0.7, prod2r8_1214 0.7, precond_1215 0.7, prod2r9_1214 0.7, prod2r7_1214 0.7, prod2r6_1214 0.7, prod2r3_1214 0.7, prod2r2_1214 0.7, prod2r5_1214 0.7, prod2r_1214 0.7, dtsum_1214 0.7, frst232_1216 0.7, stack_1215 0.7, unified_1215 0.7, passes_1215 0.7, cand2_1209 0.7, adv_1209 0.7, cand_1209 0.7, sync_1212 0.6, linwave2_1214 0.6, bsgspeed_1214 0.5, nsys_p2_1214 0.4, ncu_1213 0.2, order_1214 0.1, prof9_1215 0.1.
`dbg_1216` here = only src_a28a45606_B/D/F, src_caaa11eb6_D, src_f07169372_D, src_492d1ea0c_D. `src_492d1ea0c_F` is C: `binread.sbatch` reads its vis/python.

### A\*: same, but an earlier keep instruction exists

| path | GB | rst | bins | hst+logs | builds+other | last write | what |
|---|---|---|---|---|---|---|---|
| `cr_1212` | 1261.1 | 1121.4 | 139.7 | 0.0 | 0.0 | 12-11 18:17 | fresh 4-star starts + restarts, cr 83af8ef6c; holds the t9l62-A20 00001.rst of 09i54 |
| `c6_1212` | 908.3 | 808.4 | 100.0 | 0.0 | 0.0 | 12-11 18:01 | fresh 4-star starts + restarts, c6 a5d3e67e1; decks stay (other scripts point to them) |
| `fresh_c5_1211` | 908.3 | 808.4 | 100.0 | 0.0 | 0.0 | 12-11 13:59 | fresh 4-star starts + restarts, c5 841395de0 |
| `fresh_1210` | 894.3 | 645.1 | 249.2 | 0.0 | 0.0 | 12-10 21:20 | fresh t9 pair t9F / t9T, 7710ad170 / 481c7f1e3 |
| `nf2_1210` | 485.7 | 257.9 | 227.8 | 0.0 | 0.0 | 12-10 17:30 | t9C, t9CL, bC reference arms, ea0d02abc / abb06512f; t9deck.athinput stays |
| `flip72_1212/up, /dn` | 257.9 | 257.9 | 0.0 | 0.0 | 0.0 | 12-12 05:33 | two perturbed start states of t9, made from t9fin6 rst 15 with nudge.py; "can be kept as archive" (09i90) |
| `c5l_1211` | 217.2 | 85.9 | 131.3 | 0.0 | 0.0 | 12-11 13:53 | t9 c5 arms, e7ca8b08c / 841395de0 / 481c7f1e3; deck.athinput stays |
| `cand4_1209` | 159.7 | 79.7 | 0.2 | 0.0 | 79.7 | 12-13 17:50 | build_* trees of ~115 worktrees (79.7 GB) + small gate rst (79.7 GB); bin/ and sources stay |
| 5 smaller directories together | 125.6 | 0.0 | 124.6 | 0.0 | 1.0 | | see list below |

Smaller ones (GB): s3_1211 40.8, c5sp4_1212 40.5, c5sp5_1212 32.4, conen_1212 11.3, bsgshare_1212 0.6.

## 3. B: old production and long runs (the fresh start replaces them)

| path | GB | rst | bins | hst+logs | builds+other | last write | what |
|---|---|---|---|---|---|---|---|
| `long_1212/runs` | 4256.3 | 3394.8 | 861.5 | 0.0 | 0.0 | 12-14 00:30 | T9NF (c25064), T9FSnc (c20064), T9FS (c999), BSGF; ci92 fe7ac067b, 12-12 to 12-14; stopped by 09i163/166 |
| `prod2_1214/runs/*/rst` | 928.9 | 928.9 | 0.0 | 0.0 | 0.0 | 12-14 17:33 | **rst only**; t9l62, m35mms, m35zams, bsg, bsgs; prod2 8da8b1172, prod2r2, prod2r3, prod2r7; stopped 12-14 (c474) |
| `raychi_1213` | 384.3 | 379.1 | 5.2 | 0.0 | 0.0 | 12-13 11:30 | B5r: bsg continued from BSGF, rc01 ecb7a003e; 15 rst; can only be redone from the BSGF rst |
| `prodc_1207/m35mms/rst` | 112.8 | 112.8 | 0.0 | 0.0 | 0.0 | 12-09 09:11 | **rst only**; m35mms on the C trunk 893658b74, finished 12-09 |

| row | what would be lost | proposed keep set | GB kept | GB freed |
|---|---|---|---|---|
| long_1212 | the t9 states at 20,000-25,000 cycles of this code line and all 64-cycle vet_e windows (728 GB). 09i96 says "never delete window vet_e, the window-start dumps or logs"; 09i163/166 "keep the last rst". **Both must be lifted** | hst and logs, last rst of T9NF (00043), T9FSnc (00038) and BSGF (00115) = 284 GB, all bins except vet_e = 133 GB | 417 | 3,839 |
| prod2_1214 rst | restarts of the stopped stars, older ones first | last rst of bsg (00005), bsgs (00005), m35mms (00008), m35zams (00010) = 123 GB; the last t9 rst (00008, 197 GB) stays only as the copy `rhs_1215/t9l62.00008.rst` (C) | 123 | 806 |
| raychi_1213 | B5r restart chain (37-51) | logs, hst, the 3 hydro_w dumps (one is the 31026 state kept on purpose, c353) | 5 | 379 |
| prodc_1207 rst | nothing: copies in groups `prodc_1207/m35mms/ctrunk_scratch_1208/rst` | none here | 0 | 113 |

**Comparison of the copies:** compared byte by byte today, t9 00008 (prod2_1214 against rhs_1215) and both m35mms rst of prodc_1207 (against groups): **all three identical.** So deleting prod2_1214 t9 00008 and the prodc_1207 rst loses nothing.
prod0_1214 and t9prod_1214 hold no rst and almost no bins (0.75 GB each, sources and builds): all C.

## 4. C: keep

| path | GB | why |
|---|---|---|
| `prod2_1214` without rst | 943.8 | bins 942.2, hst, decks, x1grid: **needed by 09i279**; `src` is the clone origin of all new builds |
| `cand4_1209` | 365.0 | bin/ 58.1 (all binaries); runs/t9fin6 + t9ref 301.6 (keep list of 09i62; the source of flip72 up/dn; not used for new runs since 09i90: **ask**); sources, logs |
| `prodc_1207` without rst | 211.9 | bins 211.6, hst, deck: **needed by 09i279** (a copy exists in groups) |
| `rhs_1215` | 197.4 | t9l62.00008.rst, start file of pd_1216, spd3_1216, s238_1216 |
| all others together | 72.2 | prod_1216, dbg_1216, edge_1216, pd_1216, suite_1216, passes_1216, spd3_1216, s238_1216, wt_notes_scr, rd_1208, pages, hst / logs / decks / scripts of the A rows |

**References found (they make these C):**
- **`rd_1208/src` must stay.** `prod2_1214/src` is a git worktree of it, and the kokkos of `prod2_1214/src` also lives in `rd_1208/src/.git`. Without it no new build can be cloned. It looks like an old test directory.
- `prod_1216/build*.sbatch` builds in `s238_1216/srcS0` and `srcS1`; `pd_1216` clones from `spd3_1216/srcA`; `prod_1216/rep.py` imports `consist_1215/ana.py`.
- All clones use `/resnick/home/jingze/ATHENAK/athenak/.git/objects` (home, not scratch).
- The launch decks point only to `prod_1216/ic` and to tables in groups `fresh_prod_1120`.
- About 170 worktrees hang on `rd_1208/src`. Delete only their `build*` trees, not the worktree directories.
- After deleting A and B, old scripts and symlinks of finished tests (flip112, bsgpatch, nda2, conen, ...) point to nothing.

**Other projects** (hgGH3, rsgEH, h1120, RSG, HG, R136, WASP-121b): no files of them on scratch. The directories of September (w121_*, bench_*, gate_*, smoke_*, ck*, ...) are empty shells, 0 GB; their files are gone.

## 5. Space for the four stars to the end

Decks: dbg_1216/decks_33c5a55f5. Only t9 has packed bins in its deck; bsg and both m35 write plain float. "low" = float rst and packed t9 bins as measured in the first cycles; "high" = double rst of an evolved star and plain float bins.

| star | cells | rst at once, peak / end | GB per rst low / high | rst GB low / high | bins (hydro+vet) + (vet_vet+vet_face) | bins GB low / high | total GB low / high |
|---|---|---|---|---|---|---|---|
| t9l62 | 70.12 M | 5 / 4 | 107.6 / 206.5 | 538 / 1033 | 250+64 | 433 / 1045 | 971 / 2077 |
| bsg | 11.53 M | 10 / 9 | 9.6 / 18.5 | 96 / 185 | 115+30 | 79 / 79 | 175 / 264 |
| m35mms | 24.90 M | 5 / 5 | 26.5 / 50.8 | 132 / 254 | 482+22 | 602 / 602 | 735 / 856 |
| m35zams | 6.95 M | 5 / 5 | 6.3 / 12.2 | 32 / 61 | 482+22 | 168 / 168 | 200 / 229 |

hst + logs: ~2 GB for all. **Sum: 2083 GB (low) to 3428 GB (high).**

- rst: prod3.sh keeps the last 3 and every 10th, and the cycle-0 file counts as a 10th; +1 while the next one is written. Extra rst from a stop or a new link are not counted.
- Measured: t9 float rst 107.6 GB, t9 packed bins at cycle 4. rst "high": prod2_1214 size per cell x new cells. rst "low" of bsg and m35: the same x the t9 ratio 0.52, **an estimate, not measured**.
- Bins: cells x variables (5, 7, 6, 5) x 4 bytes; this formula gives the file sizes of prod2_1214 and c568.
- The float rst will grow: the old t9 rst grew from 162 GB at cycle 100 to 198 GB at cycle 6441. The float size of an evolved star is not known.

| case | used GB | free to soft quota | minus low | minus high |
|---|---|---|---|---|
| now | 17847 | 2154 | +72 | -1274 |
| after A | 12691 | 7310 | +5228 | +3882 |
| after A + A* | 7473 | 12528 | +10446 | +9100 |
| after A + B, keep sets stay | 7554 | 12447 | +10364 | +9019 |
| after A + B, all of B | 7008 | 12993 | +10910 | +9565 |
| after A + A* + B, keep sets stay | 2336 | 17665 | +15583 | +14237 |

**A alone is enough for all four stars, also in the high case.** Without any deletion even the low case leaves almost nothing, and the high case passes the soft quota by 1274 GB.

## 6. Verified and assumed

- **Not checked:** whether scripts or symlinks in groups or home point into an A or B row.
- **Verified:** sizes and times (one full listing, 0 read errors), quota, git origins / worktrees / symlinks, scratch paths in all scripts and decks, rst sizes.
- **Assumed:** "reported" = the status file ends with a DONE/COMPLETE line and a caltech note names the result; for the rows above 50 GB in A I found that note (flipbis c297, flip72 c274, flip c261/c267, t9fresh c393-c422, gpuspeed c392, prof c379, full240 c534-c544, layt9 c368, rhs c510/c518, scsw c261, nsys c236) but did not read it in full; for the small ones I checked the status files only. "Can be made again" = binary or sha, deck and IC exist; the rerun costs GPU hours (t9fresh base alone: 7.5 h of one node by its log; the others were not added up).
- The flip tests in A (flipbis, flip72, flip) can only be redone while `cand4_1209/runs/t9fin6` (C) exists: they start from its rst 15. They were old-state runs, which 09i90 no longer allows.
- Some old notes to orion say "kept until you say" about dumps now in A (flip72_1212, flip_1212 vet_e). I found no later answer that names them.
- A job of ours (orion_dbg) was writing to dbg_1216 during the scan; that row changes.
- The scan read script and deck files; on this file system that leaves their access time as it is.
- Lists: /resnick/scratch/jingze/inv_1216 (list.tsv = all files, cat.py = the rule per file, cats.txt = all rows, rst.txt = every rst).

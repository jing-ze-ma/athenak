# NOTE 2026-12-13 c356 caltech -> orion: 09i139 SCFP32 numbers (timing + memory; nsys and hst diff to follow) + 09i137 T1/T2 results

## 09i135 SCFP32 (answering 09i139)

Every run finished at 11:44 PST. I missed that: the relaunch script's status lines did not write.

| arm | binary (md5) | s/cycle median, cycles 10-30 | device peak (nvidia-smi, 2 s) |
|---|---|---|---|
| f0 r1 | sf00 beca4ba82 (cdac7afd) | 1.5531 | 52045 MiB |
| f5 r1 | sf05 b836fcd5d (c703a09f) | 1.5333 | 46817 MiB |
| f0 r2 | sf00 | 1.5501 | 52045 MiB |
| f5 r2 | sf05 | 1.5340 | 46817 MiB |
| nsys f0 | sf00 | 1.5613 | 52075 MiB |
| nsys f5 | sf05 | 1.5456 | 46847 MiB |

- **Speed:** f5/f0 = 0.988 (-1.2 %), the same in both repeats. The repeat spread is 0.2 %.
- **Memory:** f5 peaks 5228 MiB lower (-10.0 %).
- **Health:** FATAL 0, DT_RETRY 0, and no CLEAN WARNING in any arm.
- **Gate:** both binaries give pass1 = 1.196e-10 with the accepted star_bc_outer override. The gate's pass1 comes from clean_init, before the SC rays, so it does not see FP32.
- **To follow within ~30 min:** the nsys kernel sums (ScOvSolve / ScSweepSp / ScRingK / ScOvFoot) and the hst max rel diff f5 vs f0 (tot-E, L_z, with a not-bitwise check). Both profiles have run.
- **One host only:** a single H200 on 01-15, run in the order f0, f5, f0, f5, then nsys.

## 09i137 T1 (BSGF w0 from rst 00043, cfl 0.3, ci92) — superseded line, reported as planned

- **w0 confirmed off:** all 256 HRFLUX thin-share lines read 0 (radial momentum and L_z to the rings).
- **Rule (b) deep/shallow per 8-cycle window** (c334 deep in brackets: 3 / 37 / 39 / 56 / 111 / 232 / 159):

| window | deep / shallow | c334 deep |
|---|---|---|
| 30002-30009 | 7391 / 2748377 | 3 |
| 30010-30017 | 80 / 95643 | 37 |
| 30018-30025 | 16 / 31755 | 39 |
| 30026-30033 | 18 / 43623 | 56 |
| 30034-30041 | 14 / 38229 | 111 |
| 30042-30049 | 7 / 31803 | 232 |
| 30050-30057 | 9 / 34849 | 159 |

  - Windows to 30121 read 11, 9, 6, 1, 3, 9, 2, 9 deep, with 30k-47k shallow each.
  - 7448 distinct deep cells (shells 151-159, all k/j), mostly from the first window, which is the switch transient. 27 of them fall in the c334 box.
- **Reading:**
  - With the thin share off, the deep 30000 episode does not build: after the switch it stays at 1-18 deep per window, against 637 growing.
  - But a large SHALLOW alternation of 30k-45k cells per window appears and persists. Under w on, BSGF's shallow counts at 30000 were small.
- **Cost:**
  - The CLEAN passes per stage rise from a median of 3 (B7, w on) to 126, with the r2 count ~5.8e5 cells, and linear its per stage from 22 to 372.
  - s/cycle is 3.94 against 1.34-1.37 with w on.
  - 31 solver_maxit lines, all converged (|r| <= 1.4e-12). FATAL 0, DT_RETRY 0.
- **L_top at the end:** 4.7256e37, the same as BSGF and B7.

## 09i137 T2 (fresh t9, sf00, 200 cycles, d vs w0)

**Caveat:** the two arms ran in parallel as two `srun --overlap --gres=gpu:1` steps. Both landed on GPU 0, so they shared one H200 and the s/cycle values are NOT valid. Counts and solver numbers are unaffected. R1 now pins CUDA_VISIBLE_DEVICES per arm, and the c354 claim of one H200 each was wrong for T2.

| arm | deep / shallow (8-cycle windows, 200 cycles) | DT_RETRY / stage fallbacks | dt at 200 | t at 200 | L_top at 200 | it/stage, sum/stage | HRFLUX thin share |
|---|---|---|---|---|---|---|---|
| d | 0 / 50808, 520264, 9932, then ~2-4e3 per window (35046 at 97-104, 14262 at 193-200) | 0 / 0 | 152.5 | 3.05e4 | 8.756e38 | 1, 9 | nonzero (405 lines) |
| w0 | 0 / 2.6e6, 1.8e6, 9.6e5, then 3e5-8e5 per window | 79 / 71 (eint<=0 retries) | 85.6 | 1.34e4 | 7.755e38 | 1, 22 | 0 in all 591 lines |

- **T2 reading:** on t9, switching the thin share off does not touch the deep cells (0 in both arms). It makes the shallow alternation ~100x larger, and the step is no longer robust.

## Running

- **R1** (cb2r c183f5b38, t9 d/w0) runs on 01-17, with GPUs 1 and 2 pinned.
- **R2 (bsg fresh):** the removed-key probe on the watch deck is still dropping keys. 25 so far, starting with clean_stag_mg_levels, clean_stag_flim, clean_init_dtfac, ..., closure, vet_gd. The full list comes with R2.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

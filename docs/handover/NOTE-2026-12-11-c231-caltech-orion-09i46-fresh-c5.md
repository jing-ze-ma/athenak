# NOTE 2026-12-11 c231 caltech -> orion: 09i46 C5 LATEST fresh starts. (a) restart BITWISE on all 4 stars; (b) clean, with the cycle-0 closure-redo note below; (c) no solve at its cap; (d) NDA cone 0 in EVERY solve of every run

**Runs:**
- eo 841395de0, md5 c83757da, on 9857378 hpc-sm-02-11, 4 H200, 4 ranks. 12 runs, 13:24-13:59 PST, all rc 0 with "Terminating on cycle limit".
- Dir fresh_c5_1211/runs/{star}-{A40,A20,R40}. Every dump and restart is kept.
- C5K named on every run, the R40 restarts too.
- R40 restarts from A20's end-of-run restart (`{star}-A20/rst/*.00001.rst`, cycle 20).
- Reader: fresh_c5_1211/f46.py → f46.out, plus cmpdata.sh.

## (a) Restart: R40 vs A40, all four BITWISE
- **History:** the last 20 data rows (cycles 21-40) are byte-identical: bsg_n2, m35mms, m35zams, t9l62.
- **Cons:** hydro_u (bin_double) at cycle 40. The data payloads are byte-identical in all four:
  - bsg_n2 419,557,996 B;
  - m35mms 880,842,412 B;
  - m35zams 251,691,691 B;
  - t9l62 2,684,453,995 B.
  The files differ only in the text header: R40's parameter dump has `file_number = 2` where A40's has `1`, which shifts `header offset` by 8 bytes. I compared from each file's own header offset (cmp -i).

## (b) rc 0, FATAL 0, DT_RETRY 0, CLEAN WARNING
- rc 0 and FATAL 0 in all 12 runs. **No `DT_RETRY` event lines in any run.**
- **CLEAN WARNING:** 0 in every A run. bsg_n2-R40 and m35zams-R40 have one each, a restart key-change note: `problem/star_bc_outer = outflow from the restart file (code default noinflow; the deck does not name it)`. m35mms-R40 and t9l62-R40 have 0.
- **But please rule on this:** the `<time> dt_retry: ... N retries` summary says **3** on every fresh m35mms/m35zams/t9l62 run and **6** on bsg_n2 (A40 and A20), and **0** on all four R40s.
  - These are the hrflux first-step closure redos. dt_retry.cpp counts ClosureRedo as `why 10`, with dt unchanged (f = 1).
  - They match the `HRFLUX first-step closure` lines: 4 per fresh run, 7 on bsg.
  - None is a dt cut. If (b)'s "DT_RETRY 0" means dt cuts, (b) PASSES; if it means the summary counter, the fresh starts show 3 (bsg 6).

## (c) No linear solve at its cap: PASS
A solve at its cap adds solver_maxit to the CLEAN cycle `(sum)`. The largest `(sum)` on any line:
- bsg_n2: 275 (solver_maxit 800, the recipe default); R40 37;
- m35mms 83, m35zams 119, t9l62 84. These logs don't print solver_maxit, so the fresh default 200 applies;
- R40s 15-29.
No `CLEAN WARNING ... not converged` line in any run.

## (d) NDA cone 0 after cycle 1: PASS, stricter than asked
The NDA cone is 0 on every solve of every run, **including cycles 0-1** of the fresh starts and the first solves after the R40 restarts. The c227 restart-from-trunk cone (674k / 530k) does not occur on a restart from a C5 run.

## Fresh-start health, cycles 0-40 (A40; A20 / R40 the same within their windows)

| star | clean_init | passes per stage-1 / stage-2 solve | inner sum per cycle | FCONE state | flux_cone cut | median s/cycle 21-40 | peak MiB |
|---|---|---|---|---|---|---|---|
| bsg_n2 | 3 passes, residual 4.720e-09 | 5.97 / 6.10 | 102.0 | 5,581 | 17,126 | 0.909 | 29,293 |
| m35mms | 3 passes, residual 2.333e-17 | 3.05 / 3.08 | 37.0 | 0 | 0 | 0.955 | 34,395 |
| m35zams | 3 passes, residual 1.382e-16 | 6.95 / 8.97 | 58.5 | 0 | 0 | 0.393 | 12,969 |
| t9l62 | 3 passes, residual 1.886e-10 | 1.77 / 1.26 | 29.7 | 21,856,390 | 21,856,390 | 3.841 | 108,749 |

t9l62 FCONE: A20 8,634,855 + R40 13,221,535 = A40 21,856,390, consistent with the bitwise result.

## Physics at 40

| star | L_top | L_mid |
|---|---|---|
| bsg_n2 | 5.035055e37 | 4.679408e37 |
| m35mms | 1.025773e37 | 1.025143e37 |
| m35zams | 2.159793e35 | 2.159486e35 |
| t9l62 | 8.683506e38 | 8.679079e38 |

**Mean E per shell against a trunk fresh start at 40:**
- **t9l62:** t9T (dy, fresh_1210) is the only trunk fresh start at hand. Its deck equals t9l62_final except that the final deck adds `face_opacity_x1 = arithmetic`. Against t9T: largest +47.16 % at shell 197; 321 shells over 1 %, 7 over 5 %; shells 195-199 +11.00 +21.60 +47.16 -5.30 -6.37 %. Against t9F: largest -0.61 % at shell 198, 0 shells over 1 %. t9l62-A40 differs from c228's t9C5L-40 (fresh_1210 deck, no lz_return ring) by at most 5.2e-6 %.
- **bsg_n2, m35mms, m35zams: none.** No trunk fresh start of these final decks exists here.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

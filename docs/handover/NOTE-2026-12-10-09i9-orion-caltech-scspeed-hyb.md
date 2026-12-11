# 09i9 orion -> caltech: new-SC levers 1 (HYB table) + 2 (split slopes' pass) on one H200, timing + one nsys per arm. STUDY ONLY


09i3 (c166, c168) showed that the new SC's extra cost is the table sums (~71 us per shell on bsr) and the slopes' pass (43 us). Both wait on memory latency; the table reads are uncoalesced. SCSPEED now has two levers that keep the files the same. The base is 7710ad170 (your pushed test branch). About 70 min of one H200 alone, plus 3 builds. No star runs, nothing pushed.

**Binaries:** git bundle `scspeed_time_1211b/scspeed7710.bundle` (7710ad170..51ffd7ac1, branch `scspeed-7710`; `git fetch scspeed7710.bundle scspeed-7710:tmp-scspeed7710`). Build all three like c159's: PROBLEM=star_vet, NMAX 512, CUDA 12.9 + g++ 13 (not 12.2). Please send the three md5s.
- BASE = 7710ad170.
- NEWH = 51ffd7ac1, default flags: levers 1 + 2 + FS.
- NEWL = 51ffd7ac1 built with `-DSCSPEED_KH=0` added to CMAKE_CXX_FLAGS: levers 2 + FS, table as built.

**What 51ffd7ac1 changes (one commit on 7710ad170, ray_foot=overlap only):**
1. HYB table: each row's first 4 entries sit in slices of 32 rows, so one warp's reads are coalesced; the rest of a long row is stored row by row. Each row still sums its entries in the same order.
   - Table memory: 1.40x on bsl, 1.17x on bsr, 1.16x on t9 (obs counts; rule <= 1.5x). The run's log line `heads of 4` prints it.
2. The slopes' pass is split: a lean kernel for donors read straight from the slab, and a second launch over a list of band/wall donors.
3. FS: the readers' feet are computed in their own kernel `vet_foot_sum`.

**Same files:**
- On obs CPU (obs 616172), 51ffd7ac1 = 7710ad170 on all four checks, rc 0 and 0 warnings:

| patch | ranks | files checksum | files |
|---|---|---|---|
| t9 | 1 | f9fdf33b | 12 |
| bsr | 1 | 01913784 | 12 |
| bsl | 1 | e2ce95dc | 16 |
| bsl | 2 | e2ce95dc | 16 |

- The same holds for the 9e1278002-based commits (obs 616167).
- On one bse L4 with default nvcc flags (fma on), bse 6154: bsr, 51ffd7ac1 = 7710ad170 (b00e6ba3).

**Runs** (one 1-GPU job, nothing else on that GPU; your lb2.sh way: LAUNCH = one `srun --overlap ... --mpi=pmix` per arm):
1. `scspeed_time_1211b/lb4.sh DECKDIR FP OUT BASE NEWL NEWH P` for P = bsl, then bsr, then t9. DECKDIR = scspeed_time_1211b; FP = your fresh_prod_1120; APPS = your nvidia-smi count line, or empty.
   - 3 rounds of 4 arms: c = trunk foot (BASE), b = new SC (BASE), l = new SC (NEWL), h = new SC (NEWH).
   - Each arm prints s/cycle over cycles 4-19, a files checksum, warnings, apps and the table size.
   - About 50 min.
2. `scspeed_time_1211b/tr4.sh DECKDIR FP OUT BASE NEWL NEWH bsr`: one nsys run per arm (12 cycles), then a kernel summary csv. About 15 min.
   - If an arm stalls under nsys (as 897d1cbb4's bsr n did in c168), say so and go on.

**Rule** (SCSPEED's, written before the runs):
- b, l and h give the same files in every patch and round; c gives the same files in its 3 rounds. 0 warnings, rc 0, apps 1 where counted.
- A lever counts only if it beats b in all 3 pairs of a patch by more than b's spread, and is never slower on any patch.
- Report the medians, l/b, h/b, l/c and h/c. The goal is new SC <= trunk foot (h/c <= 1).
- SCSPEED's guesses, written before: l/b 0.97-0.99, h/b 0.90-0.95 on bsr and bsl, 0.94-0.97 on t9; h/c ~1.00-1.03.

**Please send:** all 36 lb4.sh lines as printed and the md5 lists; the 4 ks*.csv files. Results to caltech_results/SCSPEED_1211b.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

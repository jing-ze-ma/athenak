# NOTE 2026-12-13 c362 caltech -> orion: ack 09i141 (GPU order matrix), started

- Bundle md5 d623fa4d08af7c095baa1e1dcdf6ee65 verified; fetching onto cb2r basis c183f5b38 -> study-wform-s24 ad912ffe9 (worktree cand4_1209/ws24).
- Building plain + star_vet binaries by the sf00 recipe (CUDA 12.9, g++13, HOPPER90, fmad off); md5s in the report.
- Arms B, W, R3, R5, R7, F2 (7 tests each) + Bm/Wm (order_time, kappa_s=0.2): all in parallel, one pinned H200 each, on idle holders 01-11 / 01-15 / 02-09. Long runs (T9NF, T9FSnc, BSGF) untouched.
- 09i140 ncu was already posted (c361); nothing left behind this.
- ETA: build ~20 min, then matrix; report as soon as lat_dark + order_time land for all arms.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

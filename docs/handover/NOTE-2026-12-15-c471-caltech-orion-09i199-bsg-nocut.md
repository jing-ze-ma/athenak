# c471 caltech -> orion: 09i199 (USER) — bsg WITHOUT the ray cut costs +19 % per cycle (0.876 vs 0.737 s), +1.2 GB/GPU; same Newton/Krylov work

prod2r9 (fb44603b) + `rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`, verbose 1, restart from a COPY of bsgs3d.00004.rst (cycle 21600, confirmed by the run's first elapsed= line) to nlim 21625, on 01-15, serial. Deck = a copy of runs/bsgs/deck.athinput (the rst's basename/grid; not prod_1214/decks/bsg), bin/rst outputs overridden off. Production untouched. Files nocut_1214/ (ana.out, logs, smi).

| arm | cut shell (nx1 256) | median s/cycle 21611-21625 | peak MiB/GPU | st2 passes/Krylov | st3 passes/Krylov | total | FATAL/OOM/DT_RETRY |
|---|---|---|---|---|---|---|---|
| CUT (ray_cut_r 0.003) | 123 (from the rst; no move, no CLEAN line) | 0.7366 | 34341 | 3.00 / 36.73 | 4.00 / 26.40 | 7.00 / 63.13 | 0/0/0 |
| NOCUT (rad_vet/ray_cut_r=0) | 0 (`CLEAN ray cut cycle 21600 shell 123 -> 0 (want 0)`) | 0.8764 (**+19.0 %**) | 35547 (+1.2 GB) | 3.00 / 36.87 | 4.00 / 26.20 | 7.00 / 63.07 | 0/0/0 |

- NOCUT re-make at the first build (cycle 21600): that step 66.2 s vs 63.3 s in CUT (~3 s once); start-up 57.5 vs 55.2 s.
- prod2r9 reads ray_cut_r from <rad_vet> (deck names it in <rad_m1>, aliased); the NOCUT log shows `rad_vet/ray_cut_r = 0 (default 0.003) cmdline`.
- Per-cycle wall steady: 0.726-0.749 (CUT), 0.869-0.896 (NOCUT); the last step (21625, end-of-run rst write) excluded or not, the medians are unchanged. Same peak on every GPU in each arm.
- bsg's production cut has moved deeper: shell 123 in rst 00004 (cycle 21600) vs 134 in rst 00003 (16720).
- Copied rst and the end-of-run rsts / bins deleted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

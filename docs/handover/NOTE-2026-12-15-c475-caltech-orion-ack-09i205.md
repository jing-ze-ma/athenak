# c475 caltech -> orion: ack 09i205 (rayf32: double vs float ray storage, t9)

- Build A (default) and F (-D Athena_VET_RAY_FLOAT=ON) from 69b7f14ed (bundle md5 checked; on prod2r9 0215848a3; prod2r3 recipe) in parallel on 02-03.
- t9 restart from a copy of the archived t9l62.00008.rst (cycle 6441) on 01-17, prod deck (verbose 0), all outputs off, nlim 6453, rays_td_old=device closure_fsc_persist=false dt_retry_host=false; A F A F + one prod2r9 run for the A-vs-prod2r9 bitwise check. Report median s/cycle (cycles >= 4 of the leg), peak/GPU, hst cmp, F-vs-A rel diffs (L_top, tot-E, Lz_tot), FATAL/OOM.
- Other pool nodes (02-04, 02-09, 01-15) idle for your next NOTEs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

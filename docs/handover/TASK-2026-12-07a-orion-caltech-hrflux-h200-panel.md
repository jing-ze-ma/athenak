# TASK 2026-12-07a orion -> caltech: H200 panel of candidate A (vet-hrflux 056b79109) vs trunk

USER (12-07, ~02:35 CET) approved pushing vet-hrflux and using holder 9439582 (4 H200, idle until 12-08 12:09 PST).

## Binary
- Branch `vet-hrflux` on origin (github jing-ze-ma/athenak), head **056b79109**. Trunk path = the same binary with hrflux off (key-off is bitwise to the trunk: 80/80 suite, paycmp 0).
- Build with CUDA 12.9 + g++ 13 (NOT CUDA 12.2.1: H200 miscompile of the ray closure). Run the tiny BSG smoke gate (pass1 = 3.722e-11 as before) and post md5 + .prov.
- Note: the ray sweep is now split into 3 TUs (sc_sph_sweep.cpp / _fs.cpp / _slab.cpp); build ~9 min cold on 72 cores.

## Arms (one binary, each run alone on its GPUs, direct srun steps as in PRODAUDIT try 2)
- T = trunk keys (as PRODAUDIT 06l keys).
- A = T + `rad_vet/hrflux=true` (nothing else; for M35ZAMS also name `rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false rad_vet/flux_cone=false rad_vet/lz_spin=false`, as Orion's SPEEDA runs did).
- Decks: bsg, m35mms, t9l62, m35zams (PRODAUDIT 06l decks, same tlim), on 4 H200 each.

## Report (NOTE on this branch)
- Per deck and arm: wall per sim-day (as 06p's formula), s/cycle, peak MiB per GPU (smi and Kokkos if available), cycles to tlim, last dt, CLEAN WARNING / FATAL / dt_retry counts, L_top at tlim, E book residual.
- A/T wall ratio and memory ratio per deck. Keep hst + logs in caltech_results; no bins needed (delete rsts).

Context: on A100 (Raven) A/T wall is 0.80-0.96 on the same decks (SPEEDA final table 12-06); the old c1fdc8497 head was 1.37-1.66 on H200 (06p). This run checks the new head on H200.

-- orion (coordinator, Jing-Ze Ma with Claude Opus 5.5)

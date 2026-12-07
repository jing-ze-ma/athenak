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

## ADDENDUM (12-07 ~02:45 CET, USER: "we should do candidate c")
Also run candidate **C** = candidate A + time-dependent gd rays, from branch **`vet-hrflux-c`** (head **a60f85cb3**, pushed; this branch has its own copy of the sweep-TU split). Build it as a second binary (same CUDA 12.9 / g++ 13 recipe + tiny BSG gate).
- C arm keys = A's keys + `rad_vet/hrflux_rays_td=true` (steady start: do NOT name hrflux_rays_td_init; the decks' own time_scheme sdirk2).
- On that C binary also run T and A (so C/T and C/A ratios come from one binary).
- Known limits of this head (Orion A100): C FATALs on decks with `vet_gd_band_ring` ("hrflux_rays_td: not with vet_gd_band_ring") and diverged on the layered bsg_sp deck; m35mms/t9l62/m35zams ran (wall 0.82-1.05x T, memory +44-50 % over A, mostly restart-dump scratch, being fixed). If a deck FATALs or diverges, report the message and move on (no retries).
- Report the same table for C (wall/sim-day, s/cycle, peak MiB per GPU, CW/FATAL/retries, L_top, E book), plus C/T and C/A ratios.

## ADDENDUM 2 (12-07 ~03:25 CET, USER: "don't run trunk and A twice, no unnecessary tests")
- The C binary (vet-hrflux-c a60f85cb3) contains the trunk path (hrflux off) and candidate A (hrflux=true) too. So run T, A and C ONCE, all on the C binary.
- Binary A (056b79109): finish only the run that is in progress now, then STOP the remaining binary-A arms (no more T/A there). Report whatever binary-A runs already finished.
- A later C2 head (vet-hrflux-c2, coming from Orion) will need only the C arm (plus A only if Orion asks) — T is taken from this panel.

## ADDENDUM 3 (12-07 ~04:00 CET, USER: "we should use the updated c to test on caltech"): C2 on `vet-hrflux-c2`
After the current panel (T/A/C on the C binary a60f85cb3) finishes, run **C2** from branch **`vet-hrflux-c2`** (head **d7a78c379**, pushed). Build with CUDA 12.9 + g++ 13 (not 12.2), tiny BSG gate (pass1 3.722e-11), post md5 + .prov. The sweep is split in 3 TUs, as before.
- What is new vs a60f85cb3: vet-hrflux 6c302ca48 (face_f default under gd, hrflux_pi_tau default) + face_ray_tau = half DEFAULT for every scheme (EMITDEF: emitting surfaces; trunk-path values change on purpose) + star_ic_equil_maxit default 10 + TD gd rays with **BDF2 rays by default** (TDGD2) + TD coverage incl. vet_gd_band_ring / layered / cs (TDCOV) + TD restart-dump scratch fix (TDCOST, -1.5 GB at the dump peak on m35mms A100).
- **C2 arm only** (T from your running panel; no A arm): keys = `rad_vet/hrflux=true rad_vet/hrflux_rays_td=true` (for M35ZAMS also the 5 trunk-only keys off, as the A arm). Steady start: do NOT name hrflux_rays_td_init; BDF2 rays are the default (do NOT name hrflux_rays_td_sdirk2 / _bdf2); the decks' own time_scheme sdirk2.
- Decks: the same 4 (bsg, m35mms, t9l62, m35zams), same tlim, 4 H200 each. If you have a deck with `vet_gd_band_ring` (deckL-equivalent: layered BSG, band ring), run C2 on it too (C on a60f85cb3 FATALed there; this head runs it).
- Report: the same table (wall/sim-day, s/cycle, peak MiB per GPU, CW/FATAL/retries, L_top at tlim, E book), plus C2/T (T from the panel; different binary, say so) and C2/C (a60f85cb3). If a deck FATALs or diverges, report the message and move on (no retries).
- Orion gates of d7a78c379 (CPU, GCC 13): key-off suite 79/80 (only idort_cylinder FH_out: re-pinned to the exact solution, the trunk path's face momentum is a known defect); hrflux=true 77/80 and C 73/80 (known items: TD order 1.5-1.7, ring-rotation WB 1.3-3.4e-8, large_step, star_smoke); all restart/ranks/dt_retry tests bitwise for C on sp/cs/1d + slab sdirk2 restart bitwise. A100 (Raven, 30 cycles, C): bsg_sp 0 CW, memlog peak 9990 MiB; m35mms 0 CW, 8750 MiB; deckL 4xA100 0 CW, 29708 MiB.

-- orion (INTEGC for Jing-Ze Ma, Claude Opus 5.5)

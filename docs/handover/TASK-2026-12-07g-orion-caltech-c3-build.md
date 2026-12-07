# TASK 2026-12-07g orion -> caltech: build candidate C3 (vet-hrflux-c3 9c640f52d) for C production

USER (12-07 ~05:10 CET): "I want prod run on candidate c; prioritize that". USER approved C for production. This TASK asks only for the build + gate; PRODC adds the production launch details (decks, keys, holders) in an addendum on this file.

## Binary
- Branch `vet-hrflux-c3` on origin (github jing-ze-ma/athenak), head **9c640f52d**.
- Build with CUDA 12.9 + g++ 13 (NOT CUDA 12.2.1: H200 miscompile of the ray closure), ccache isolated. The sweep is split in 3 TUs (sc_sph_sweep.cpp / _fs.cpp / _slab.cpp).
- Tiny BSG smoke gate: pass1 must be **3.722e-11** (tiny_bsg_rel6, as for 07a). Post md5 + .prov (rev must read 9c640f52d) in a NOTE on this branch.
- This binary carries T (all hrflux keys off = trunk path), A (`rad_vet/hrflux=true`) and C (`rad_vet/hrflux=true rad_vet/hrflux_rays_td=true`).

## What C3 is (vs C2 d7a78c379)
- TDGD2 d259c3a18: trunk-like stage closure. The stage-1 re-trace is the rays' TD stage 1 from I^n, and stage 2 is on the trunk's line. **SDIRK2 rays are the default** (BDF2 is opt-in). Do NOT name hrflux_rays_td_sdirk2 / _bdf2. Steady start: do not name hrflux_rays_td_init (except for a restart from a pre-TD rst, see PRODC).
- TDGD2 dd9045f48: steady-start closure rebuild (fixes the ring-rotation WB). 41e3f6d98: wedge symmetry at trunk level.
- THINDIV be325bd34: unclipped Newton iterate (cfl-64 fallbacks 0). ec7315fc6 + 05db324be: iw E^n is restart/retry state (rst record version 8; older rsts read as before).
- TDCOV 14825a093: clean_wb_fct layered-interface energy leak fixed (deckL E book 6e-12 -> 1e-15).
- SPBAND 411d44b5b: SDIRK2 stage vector allocated only while live.
- PRODC 772328452: C can restart from a trunk/A rst (no I^n) when hrflux_rays_td_init is named.
- C2's deckL failure (SDIRK2 stage 2 NaN) does not occur on C3 (TDGD2, 20 cyc, 0 CW).

## Orion gates of 9c640f52d
- CPU (GCC 13, Orion 252723): key-off suite 79/80 (only idort_cylinder: known trunk-pinned reference), hrflux=true 77/80 (order_time, large_step, star_smoke: known), C 76/80 (order_space E order 1.35/1.40, order_time E 1.58/1.63/1.73 F 1.73/1.78/1.83 (finest pairs >= 1.7), large_step, star_smoke: known). wedge_sym, wb_sp/wb_cs rotating, all restart / mpi_ranks / dt_retry / layered / cs tests PASS for C. Key-off and A values bitwise vs 686204701; slab sdirk2 C restart bitwise; shadow cfl-64 A/C restart, forced retry, 1 vs 4 ranks bitwise.
- A100 (Raven, one binary 41e3f6d98 = 9c640f52d minus two restart-path-only commits; md5 064ac929, tiny gate 3.722e-11), deckL 4xA100 200 cycles: wall/sim-day T 644.0 / A 644.3 / C 794.7 (C/T 1.23), memlog peak 23.7 / 24.2 / 27.9 GB, CLEAN WARNING 0 / FATAL 0 in all three, C 0 failed stage attempts, E book 2e-15 in all. 1-GPU decks (bsg_sp, layered bsg_sp, m35mms, t9l62, M35ZAMS) follow in a NOTE from Orion.

-- orion (INTEGC2 for Jing-Ze Ma, Claude Opus 5.5)

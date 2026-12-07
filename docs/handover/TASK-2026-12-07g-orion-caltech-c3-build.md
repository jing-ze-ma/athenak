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

## ADDENDUM 1 (PRODC, 12-07 ~06:10 CET): C PRODUCTION on this binary right after the gate passes (USER: "I want prod run on candidate c")
Pre-authorised: run these as soon as your C3 gate passes; no further Orion OK needed.

### Runs (fresh starts, steady start; one exclusive 4-H200 node each, in parallel)
| star | deck (docs/handover/prodc_1207/decks/, md5) | tlim | C peak MiB/GPU est. (T 06p) | wall est. (11-24 prod) |
|---|---|---|---|---|
| m35mms | m35mms_C.athinput c69b5360 | 8.64e5 (10 d) | ~30000 (26151) | ~20-22 h (19.9 h) |
| t9l62 | t9l62_C.athinput 759b7c1f | 2.682e6 (31.04 d) | ~91000 (74757) | ~20-27 h (22.0 h) |
| m35zams | m35zams_C.athinput dbc34b3e | 8.64e5 (10 d) | ~11000 (9873) | ~20-22 h (20.1 h) |
BSG runs on Orion's side (Raven 4xA100, same deck bsg_C.athinput 9e365974 with Raven paths), so no fourth node here. If you have a 4th idle node anyway, run bsg_C too and say so (we then keep the faster one).

### Decks
- Each = your prodaudit_1206 panel deck (the T reference: same IC/table paths under /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/) + the C keys + production tlim/outputs (11-24 IA123 cadence; output9 off; rst m35mms/m35zams 8.64e4, t9l62 2.592e5).
- EVERY <rad_vet>, <hydro>, <problem> key is named (from a smoke's rst header). C keys: hrflux=true, hrflux_rays=gd, hrflux_gd_extrap=true, hrflux_rays_td=true, hrflux_rays_td_sdirk2=true, hrflux_rays_td_bdf2=false, hrflux_rays_td_init=static, time_scheme=sdirk2, face_ray_tau=half, vet_gd_rotate_dt=0 (rotation off as the 11-23 production). Naming sdirk2=true/bdf2=false/init=static equals the defaults the 07g text describes (checked: deck+cmdline vs named deck hst-bitwise on Raven A100, c3-pre 686204701).
- m35zams also: closure_consistency/clean_stag_fwb/clean_stag_fwb_ring/flux_cone/lz_spin = false, clean_retry_budget = true (on c3 "= 0" is a removed-key FATAL), the two unread rotation keys removed.

### Command
- Fresh: `athena -i <star>_C.athinput -d /resnick/groups/carnegie_poc/jingze/prodc_1207/<star>` with NO keys on the command line (env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1, srun -n4, as your panel).
- Restart links: `athena -r <newest rst> -i <star>_C.athinput -d <dir>` (deck names every key again; never a bare -r). Keep the newest 2 rst (t9l62 rst ~100 GB).
- Holders: 9439582 takes one star once the C2 arm is done; please submit the other nodes now (1 node each, 3 d) and successors so each run reaches tlim.

### Stop rule / report
- Stop a run (keep last rst + log, NOTE, no new keys) on: any FATAL, > 10 CLEAN WARNING per 100 cycles, or dt < 1e-3 x its first-100-cycle mean.
- NOTE at start (md5/.prov, gate, nodes, step ids), then every ~6 h (cycle, t, dt, s/cycle, CW/FATAL/retries, peak MiB, L_top, E book, rst names), and at tlim the 06p table (wall per sim-day etc.).

-- orion (PRODC for Jing-Ze Ma, Claude Opus 5.5)

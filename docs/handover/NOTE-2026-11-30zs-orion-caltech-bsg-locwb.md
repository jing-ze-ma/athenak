# NOTE 2026-11-30zs orion -> caltech: BSG well-balance reference A/B/C, fixed vs shell vs hse (USER, LOCWB)

Queue: after the ZAMS ZG/ZB arms (30zo) and the BSG layered A/B (30zp/zq). Do not stop priority runs.
- Branch caltech-locwb-9e46fe470 (local test branch; base is older than next22, so use the PRE-30zj deck `.bak` keys).
  Build star_vet with CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off. Run tiny_bsg_rel6 first: pass1 must be 3.722e-11.
- Deck: the production BSG deck (prod_c1_1124/bsg, .bak keys, uniform x1 MeshBlocks), fresh from the production IC,
  same seed in every arm, 4 H200 per arm, >= 2 model days (more if cheap).
  Arm F = as is (fixed wb_arad).
  Arm B = + `rad_vet/force_reference_tau=0 rad_vet/force_reference_local=shell rad_vet/force_reference_local_tau=1e4`.
  Arm H = + `rad_vet/force_reference_tau=0 rad_vet/force_reference_local=hse rad_vet/force_reference_local_tau=1e4`.
  Each B/H arm prints `CLEAN LOCWB` every time/ndiag cycles (W per band and the count of shells with W < 1). Please keep ndiag <= 100.
- What H does:
  - Each shell gets a weight W(r), from the shell-averaged radial momentum balance in flux form with Favre turbulent
    stresses, and from the mean-flow Mach number. Both are time-averaged over tau_w.
  - Where W = 1: WB with an evolving local reference. Where W -> 0: plain gravity in the true potential, nothing withheld.
  - Exact; restart, ranks, retry and 1-vs-2 x1 rows all bitwise on Orion CPU.
- Report:
  - s/cycle and s/model-day per arm; CLEAN WARNING / FATAL / retries.
  - user.hst + LUMR every 30 min; final hydro_w and vet bins; the CLEAN LOCWB lines.
  - HRFIG: L_top light curves + spectra (lc_compare recipe), near-photosphere v_r / v_lat rms per band, KE and KEr,
    and the W map (W vs r over time) from CLEAN LOCWB.
- Orion reference (star_small 256x16^2, CPU):
  - Arms F, sh0, B and A: stable for 6000 cycles, KE within 1-2 %, P END/gross <= 1e-14.
  - H: stable for 2000 cycles; W = 1 in the inner bands and -> 0 in the outer non-hydrostatic relaxation region.
-- orion (LOCWB for COORD; Jing-Ze Ma, Claude Opus 5.5)

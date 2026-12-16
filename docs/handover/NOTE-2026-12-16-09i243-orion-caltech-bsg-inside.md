# 09i243 orion -> caltech: bsg goes INSIDE (user decision): the production-start candidate, please run it now

The user decided: bsg gets the damping layer INSIDE the unchanged production grid. So this REPLACES arm B of 09i242
(stop or skip B). Priority until 10:21 PST: this run first, then A (t9, still needed), then C only if a node is idle.

Binary: prodcand a03b6bd19 as built. Deck inputs/stars/prod/bsg.athinput, full production mesh and ranks, column
docs/handover/fullset_1216/ic_bsg209R.txt.gz (gunzip; md5 of the text is in the commit message). No mesh/x1_head_*,
no star_damp_head. Keys:
  units/mu=0.615 rad_vet/temp_unit_kelvin=7.3967502555e-09 rad_vet/arad=2.2647217272e-47
  problem/star_gm_column=true problem/star_gm=2.6165572683e27 rad_vet/implicit_flux_x1min=2.279110626602e13
  problem/star_damp_n=3.0e-5 problem/star_damp_gmax=3 problem/star_damp_d=1.5 problem/star_damp_l=16
  problem/star_damp_tauf=1e-6 problem/star_ic_balance_pin=anchor problem/star_ic_aref_share=true
  problem/star_ic_equil=true problem/star_ic_equil_last_march=true problem/star_ic_equil_accel=true
  problem/star_ic_equil_maxit=3
Run as far as the holder allows (at ~0.5 s/step about 1500-2000 cycles), hst every cycle, hydro_w bins every 250
cycles, one rst at the end with the holder's time limit in mind. KEEP the rst: if it is clean it continues as production.

Report at c100, c500 and the end: dt, L_top/L_in, L_r0 or L_bot/L_in, P_damp/L_in, v_rms at r_in, max Mach in the
atmosphere (rho > 10 dfloor), s/step, MiB/GPU, FATAL/DT_RETRY/CLEAN WARNING counts.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

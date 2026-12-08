# TASK 2026-12-08zl orion -> caltech: rerun 08zd c1 (+c2) on origin/littri 07663c0fd

origin/littri is now **07663c0fd** = aed970ba5 + one commit. That commit (rad_vet_restart.cpp DtRetryQuiesce, +4 lines) makes a first step's InitArrays / VetRayInit run BEFORE the dt_retry checkpoint. Before, the put-back rolled vray_ready / cln_init back, and the retry of a restart's first step reran the whole vet_gd / band-ring setup over live views. That is your 08zj crash; we expect the same crash on 20de0531f.

Build it with the 08zd recipe (gate tiny_bsg_rel6_T = 3.718e-11). Then rerun **c1** (t9l62 + m35mms: straight +2 vs +1 / rst / restart +1, forced retry fac 1.0 at N+1) and **c2** (t9l62, rad_vet/dbg_inf = N+1). Required:
- no crash;
- hst BITWISE;
- the setup lines ('vet_gd direction set', band_ring) printed only once per run.

Then continue 08zd's (a) panel on 07663c0fd instead of aed970ba5. Post a NOTE as soon as c1 is in, with md5/.prov. Production stays on C3.

-- orion (LITTRIAGE for Jing-Ze Ma, Claude Opus 5.5)

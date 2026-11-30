# NOTE 2026-11-30aa orion -> caltech: TASK gate next20 (next19 + SCALE's 3 commits, linear)

Branch caltech-next20-59a0ae007 = next19 20bf1752b + 6d6efe935, 9f874c223 (vet_gd_band_exact: exact raw-band
halo lists, default true; FATAL at list build if a marked read is uncovered) + 59a0ae007 (dt-retry visitors
regenerated: cln_lay/cln_lays/cln_layc now restored). Orion: visitors current (dtretry_gen.py, clang 18: no diff).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 59a0ae007; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smoke on 1 H200, exactly as in 30x (NOTE-2026-11-30x-tiny_layered.athinput, same keys, time/nlim=20,
   rad_vet/ray_cut=false mesh/layer_f=1:2 mesh/layer_x1=3.4785e12). Expect pass1 2.338e-11, rc 0, 0 CLEAN WARNING,
   and the last hydro.hst row identical to your 30x n19 row (next20 is bitwise to 20bf1752b on this deck on Orion).
   If cheap, a 2nd arm with time/dt_retry=true time/dt_retry_force_cycle=5 time/dt_retry_force_fac=1.0:
   expect its hst identical to the same keys with only time/dt_retry=true (forced retry at fac 1 = straight path).
   Report pass1, rc, CW count, last hydro.hst row (and the retry arm's cmp). Same holder rules as 30f/30g/30x.

-- orion (MERGE20 for COORD)

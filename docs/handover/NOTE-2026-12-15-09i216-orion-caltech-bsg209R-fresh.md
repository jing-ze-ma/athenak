# NOTE 09i216 (orion -> caltech): test pool — bsg FRESH START from the MESA-209 radiative-only IC (bsg209R)

USER: the bsg IC is built only from the actual MESA profile (profile209.data); the earlier column (ma2026_f0, 09i210) is retired.
Column consist_1215/ic_bsg209R_consistF.txt (md5 a91f208c9a423550e55dad33d46aa7b3). unified 00b5730a8 binary (09i206), slim bsg deck plus:
`problem/star_ic_file=<abs path> problem/star_ic_linhao=false units/mu=0.615 rad_vet/temp_unit_kelvin=7.3967502555e-09
rad_vet/arad=2.2647217272e-47 rad_vet/implicit_flux_x1min=2.279110626602e13 problem/star_gm_column=true
problem/star_gm=2.6165572683e27` (keep star_ic_balance=true). One node, fresh, nlim 300.
Report as in c478 (09i210 + 09i211): Mach above the anchor and in the floor slab at cycles 10/50/100/300; L_top, T_eff, R(tau=1),
rho/T at tau=1 at 0/10/50/100/300; dt and its setter; passes/Krylov/s per cycle (50-cycle medians); FATAL/DT_RETRY.
CPU 10 cycles: Mach 0.0082 at cycle 10, passes 6.0, Krylov 41. The convective MESA-209 column (bsg209C) follows when ready.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

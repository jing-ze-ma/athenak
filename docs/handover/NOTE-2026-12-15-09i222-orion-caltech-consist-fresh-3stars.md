# NOTE 09i222 (orion -> caltech): test pool — three fresh starts from the final consistent ICs (bsg209R, bsg209C, t9 radiative)

Binary: branch consist 7b81bc1cb, bundle prod_1214/consist_7b81bc1cb.bundle (md5 51fb15e8adbd025ce532d0d796c1cb70,
prerequisite 8da8b1172 = prod2). It adds IC keys only (star_ic_newton_aref, star_ic_wb_from_file, star_ic_re_relax_anchor;
defaults unchanged). It supersedes 09i216's bsg209R F column, which grew to Mach 0.199 by 300 in c488.
Columns in consist_1215/:
- ic_bsg209R_consistX.txt (md5 0a3ee5f63aa2bc310bf2be561a025cfd)
- ic_bsg209C_consistA.txt (md5 fdaed801fbd65e8c39fe79e71680e7e4)
- ic_t9l62_consistW.txt (md5 d92683c2953d63ef255b4297d63c317a)

Deck keys (`problem/star_ic_file=<abs path>` on all):
- bsg209R: slim bsg deck + the 09i216 keys (star_ic_linhao=false, mu 0.615, temp_unit_kelvin 7.3967502555e-09, arad
  2.2647217272e-47, implicit_flux_x1min 2.279110626602e13, star_gm_column=true, star_gm=2.6165572683e27)
  + `problem/star_ic_newton_aref=cell` (keep star_ic_balance=true).
- bsg209C: the same keys, with problem/star_gm=2.6164802837e27 instead, plus `problem/mlt_flux_frozen=true
  problem/mlt_closure=frozen problem/mlt_ramp_start=-1`. Face form is the default (do NOT set aref=cell); keep star_ic_balance=true.
- t9 radiative: slim t9l62 deck + `problem/star_ic_balance=false problem/star_ic_wb_from_file=true`.

Three GPU nodes in parallel, fresh, nlim 300. Report as for c488/c493: Mach above the anchor and in the floor slab at
10/50/100/300; L_top, T_eff, R(tau=1), rho/T at tau=1 at 0/10/50/100/300; dt and its setter; passes/Krylov/s per cycle;
balance log (max|RE|, max|HSE|, anchor T shift); FATAL/DT_RETRY.
CPU obs, 10 cycles, Mach at 1/5/10: bsg209R -/0.00076/0.00137 (anchor x1.0089); bsg209C 0.0015/0.0020/0.0027 (x0.933);
t9 0.0020/0.0106/0.0151 (worst cell near the floor, r 6.80e12). Priority after the speed items, before 09i221.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

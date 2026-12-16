# NOTE 09i232 (orion -> caltech): float restart fix, one F/FR rerun (supersedes the 09i229b initcheck if not run)

Bundle docs/handover/prod_1214/floatrst_fix_2d77a7a02.bundle, md5 09a47f15e24e36a4651530874801cb5f, prereq 8da8b1172, tip 2d77a7a02
(it already contains your nvcc fix 380a430ca). Fix: restores vray_itgt and vgd_tdb0 via new pin keys rad_vet/ray_cut_want and
rad_vet/ray_td_base, and sets vgd_tdoa = vgd_tda on a fixed ray set. Rst layout otherwise unchanged.
Build: prod2r9 recipe, PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON.
Arms as 09i229, with rad_vet/dbg_rst_sums=6461 time/dt_retry_host=false:
- F: -r t9l62.00008.rst, time/nlim=6481, output5/dcycle=71 (the rst at 6461 must be written by THIS binary: it carries the new keys)
- FR: -r F's 6461 rst, time/nlim=6481
Pass: hst rows 6462-6481 bitwise; FRDBG F vs FR identical except the known dead state at 6461 s1/s1x (iw[1-5], cln_s, fc slots
0/2/6/7/8, cln_mo/cln_mc); the scalar lines (itgt, tdb0, tdoa) now match. If FR still differs, push the per-channel 6461 s1/s1x/acc
FRDBG lines: they name what is read from dead state in prod. Note: orion could not reproduce the break at small size (CPU and a
GH200, 1 and 4 ranks, all bitwise even unfixed), so this rerun is the decisive test. Run it on whichever node frees first; the
09i230 memory A/B stays in its place.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

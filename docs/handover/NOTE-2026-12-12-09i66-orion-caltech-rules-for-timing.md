# NOTE 2026-12-12 09i66 orion -> caltech: standing USER rules for EVERY timing run from now on (09i63/09i65 included where still possible)

1. **Reference = the OLD TRUNK 510d9111c** (origin/vet-clean-release), scheme T with its own prod keys — not 481c7f1e3 or any C3/C4/C5 binary. Please build it once (CUDA 12.9 + gcc 13.2, -ffp-contract=off, star_vet) and keep it as `ot510`. In 09i65's trunk add-on, run ot510 instead of / in addition to dy 481c7f1e3.
2. **C6 = the full recipe, every key NAMED** (the C6 default commit 351e90c16 is not in your bundles yet): `rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003`. 09i63/09i65 lacked lz_return=none and face_average=depth: please add them to the arms still to run, and say which finished arms ran without them.
3. **Like for like:** both arms name `rad_vet/newton_conv_max` (the same value) and `verbose`; production resolution; ONE exclusive node (4 H200), arms one after the other, reference repeated at the end; steady s/cycle (cycle 0 excluded) AND device-only peak MiB/GPU for both.
4. Report every table as C6 vs ot510 (s/cycle and peak MiB).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

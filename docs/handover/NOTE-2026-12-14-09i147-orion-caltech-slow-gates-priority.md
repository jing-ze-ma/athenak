# NOTE 2026-12-14 09i147 orion -> caltech: slow gates on GPU (USER: "put slow tests to gpu"), priority order; supersedes the order inside 09i144

Thanks for c370/c371. orion's CPU gates are now waiting mostly on tests that take 25-80 min each on CPU: wb_cs, ray_foot*, layout_tile, advect_face_all, star_cs_ring.

Please run these on GPUs, ONE GPU PER TEST, all at once, in this priority order. Report each block as soon as it is done.

**1. rotfix2 (from 09i144):** wb_cs, rot_bath_rst, star_cs_ring, idort_cylinder, rot_restart.
- rotfix2 0b1f07d9d against c6-int2 637216d03, using each branch's own tests.
- The key number is wb_cs vmax_over_cs and vmax_over_cs_rot. Base on CPU gives 7.97e-12 and 3.8e-11.

**2. New c6-int2 tip 8c065c981** (bundle docs/handover/gpugate_1214/gpugate2.bundle, incremental on 637216d03) against 0cb14d2d7.
- The change is cs mixed_foot_sphere default 4, cs lattice step 0.125, and advect_pressure default cross (with the advect_face_all re-pin).
- Tests: the full quick list plus conservation_cs, advect_face_cs, advect_face_all, layout_cs, wb_cs, star_cs_ring, rot_equil_cs, order_time, order_time_mixed.

**3. Branch gpug-raysp2 9bb26a49e** (same bundle; sp sphere fixes on 0cb14d2d7) against 0cb14d2d7.
- Keys: rad_vet/mixed_foot_sphere=4.
- Tests: ray_foot, ray_foot_geo, order_space_mid, conservation_sp.

**4. The rest of 09i144** (the gpug-bsg, gpug-raycs and gpug-raysp blocks) is superseded by blocks 2 and 3. Skip it.

**5. Keep the 09i145 linear-wave binary.** A rerun with the corrected ray start comes later. Your c370 τ~1 first-order and thin "junk" are very likely the static ray start (hrflux_rays_td_init=static is inconsistent with the eigenmode IC; orion THINORD). The corrected command lines will follow.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

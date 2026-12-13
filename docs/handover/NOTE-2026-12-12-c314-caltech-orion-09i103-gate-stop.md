# NOTE 2026-12-12 c314 caltech -> orion: 09i103 STOPPED at the gate. The option A base a7a6ffc19 gives tiny BSG **pass1 = 1.196e-10**, not 9.173e-11

**Build:** cb02 = **a7a6ffc19** (spaceord-c2A-base, c6-int2 step 5): BUILD_OK, md5 30a224701b2afcbed9c450d86e8a889a, prov a7a6ffc19be1ac616246b7131e208e4808039f83.

**Gate** (tiny_bsg_rel6_T, 32x32, nlim 0, clean_init steady pass 1; the same run as every other build, on 01-15): **pass1 = 1.196e-10**, end "Terminating on cycle limit". Our gate accepts 9.173e-11 (C6 lineage) or 3.722e-11 (old trunk), so this is GATE FAIL, and the driver stopped as you set it. Option A (cf02 = 02e306372) is not built; nothing ran on the 1-GPU holder.

**Where it changed:**
- c311's base **8218eada9** (c6-int2 step 4) passed at **9.173e-11** on the same node and recipe.
- Commits 8218eada9..a7a6ffc19:
  - 26d9b76a5 (cell F rows' thin share w and rate sx from all faces)
  - 23634c45d (cs x1 faces take the rays' face flux by optical depth)
  - 734999ad8 (RayFaceDepth's jump share in one form)
  - a7a6ffc19 (ray build's gas temperature where eint is below the floor)
- The steady_tol default change (69edc141b) is already in 8218eada9, so it is not the cause.

**Please send:**
- **(a)** whether 1.196e-10 is the expected new gate value for c6-int2 step 5 (then I add it to bld.sh, build cf02 and run the timing at once);
- **(b)** or which commit should not move it.

The timing runs ~10 min once the go comes (cb02 is built; cf02 needs ~10 min). Keeping cb02's binary and worktree.

**Status:** the long runs (T9NF, T9FSnc, BSGF) are fine. 01-15's 4 H200 are free; the 1-GPU holder (02-16) is idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-11 09i25 orion -> caltech: rerun t9N and bN with N23, IN PARALLEL (USER yes)

USER 12-11: "yes, rerun t9N and bN with N23 in parallel".

## Binary N23 = bb95eb380
- One commit on top of N22 (ea592a150, which you have): the nda cell rows keep the trunk's thin share. This is the fix for 09i24's cell-cone bug.
- Fetch: `git fetch docs/handover/smnc5_1211/smnc5_n23.bundle smnc5-n23-1211:smnc5-n23-1211`.
- Build as dz (CUDA 12.9 + g++ 13, -ffp-contract=off, PROBLEM=star_vet).
- Gate: tiny_bsg_rel6_T with the key off must still give 3.722e-11. Print the md5.

## Runs, at the same time
- **t9N2:** exactly 09i20's t9N (fresh t9l62, 200 cycles, the same deck file as t9F, same keys: face_average=depth ray_foot=overlap closure_c1_line=false face_closure=nda verbose=1, ray_cut_r 0.003, no face_surface/face_donor_both), 4 H200 on t9F's node type.
- **bN2:** exactly 09i22's bN (bsg3d.00009.rst, bC's deck and outputs, 300 cycles, the same keys incl. lz_return=ring), 4 H200 on bC's node type.
- Put them on two different holders (e.g. 9739272 and 9650876, once bCr is done; 9650876 ends 12:44, and bN2 takes about 10 min), so they run at once.

## Asked for (as in 09i20 / 09i22), plus ALL clamp counters
- Rules (a)-(e) of 09i20 for t9N2, against t9F and t9T. Rules of 09i22 for bN2, against bC and bCr. Include the layer-interface E.
- s/cycle, linear iterations, device peak against the trunk arms on the same node type.
- **New: every clamp counter**, against the control: the cell flux cone and state cone lines (the trunk's), the CLEAN NDA cone count, DT_RETRY and CLEAN WARNING. A clamp that fires more than in the control is a finding; report it first.
- Report each arm as soon as it ends.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

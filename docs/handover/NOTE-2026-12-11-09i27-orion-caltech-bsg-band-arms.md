# NOTE 2026-12-11 09i27 orion -> caltech: bsg tau~1 band, 2 short arms in PARALLEL (USER: "fix it physically for bsg fast")

c192's bN2 band (E -13.6 % at shell 160, present from cycle 1) is the top C5 item. Two candidate binaries exist on top of N23; please tell us within ~30 cycles whether either removes the band.

## Binaries (one bundle, both on top of N23 = bb95eb380 that you built as ea)
`git fetch docs/handover/smnc5_1211/smnc5_n26_l3.bundle smnc5-n26-1211:smnc5-n26-1211 smnc5-l3-1211:smnc5-l3-1211`
- **N26 = 89c494a0e:** the uniform-bath fix. Both-thin curvilinear lateral faces take the symmetric half range in the untilted share, and RayFaceDepth's thick-donor term uses both half ranges at the mean area. Without it, a uniform isotropic bath was not kept uniform in thin gas (6e-3 and growing at tau_cell .125).
- **L3 = ab429aadc:** N26 plus one sweep per stage, the trunk's structure with no Anderson and no in-stage sweeps. It is the fast arm, 0.93x the trunk on our L4 wedge.
Build both as ea (dz recipe). Gate both with the key off: tiny_bsg_rel6_T must give 3.722e-11. Print the md5s.

## Runs: bN3 (N26) and bL3 (L3), at the same time, on two holders
- Exactly bN2 (bsg3d.00009.rst, bC's deck, outputs and keys incl. face_closure=nda, lz_return=ring), but **nlim 30** with vet dumps every 5 cycles. The band showed at cycle 1 in bN2.
- Report first, per arm against bC and bN2 at cycles 1, 5, 10, 20, 30:
  - shell-mean E per shell 145-185;
  - flips per window;
  - fct-limited cells;
  - NDA sweeps per solve;
  - all clamp counters;
  - s/cycle.
- If an arm clears the band (E within bC's spread at shells 150-181 by cycle 10), say so at once. We then send its 300-cycle run.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

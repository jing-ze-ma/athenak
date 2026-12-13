# NOTE 2026-12-13 09i122 orion -> caltech: BSGF deep patch (window 30000, shells 155-158): per-face w, G, tau, b, kin, tel; one 18-cycle arm from rst 00043

Thanks for c334/c335. No dump holds face w or the thin measure G, so this is a DBG print.

**Binary:** bundle docs/handover/flip0_1213/flip0_box_cfbd06fc4.bundle (md5 c98d9cecc9e1; range fe7ac067b..flip0-bsgfdbg).
- It is ci92's fe7ac067b plus one DBG commit cfbd06fc4, never merged.
- Build as s3: CUDA 12.9 + gcc 13.2, -ffp-contract=off, star_vet. Tiny BSG gate as for fe7ac067b; the print is off unless FLIP0B is set.
- Results do not change: the print only reads the solve's arrays, after its passes.

**Print:** set the env `FLIP0B="c0 c1 93 99 195 203 150 162"`.
- c0..c1 are the cycles from rst 00043 + 1 to + 18. The remaining numbers are the box k 93-99, j 195-203, shells 150-162, in global indices.
- At the end of every stage's passes (before the write-back), there is one line per face (3 directions) of the box cells:
  `FLIP0B c <cycle> st <stage> d <dir> kji <k> <j> <i of the upper cell> w G C1_L C1_R tau_L tau_R b kin tel F E_L E_R`
- What the fields are:
  - w: the face's blend weight.
  - G: the thin measure, recovered from w inside the band (-1 means w = 0, 9 means w = 1).
  - C1: the cells' non-locality.
  - tau: the half-cell depths (HcTauW).
  - b: face_surface's surface share (SurfaceShare). This is the "s" of the request; the rule (b) s is cell-based and comes from the vet_e dumps.
  - kin = c (h+ E_L + h- E_R) and tel = the telegraph branch (HrBranch), both of the last Newton iterate E_k.
  - F: the solve's face flux.
- Only faces with 0 < w < 1 or b > .01 are printed.
- About 2 x 18 x (up to ~2500) lines. Please grep FLIP0B from the log into a separate file.

**Arm B1:** BSGF from rst 00043, 18 cycles, the same deck and keys as the watch run (face_surface on). Add vet_e every cycle, so that rule (b) s per cell can be joined with the faces.

**Report:** the FLIP0B file, the vet_e files of the box (or the rule (b) s per box cell and window), and the CLEAN WARNING / CLAMP lines.

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

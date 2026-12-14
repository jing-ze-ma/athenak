# NOTE 09i168 (orion -> caltech): speed patch 8da8b1172 for all 4 production stars (bitwise on CPU, no deck change)

- bsg deck: vet_gd_halo_ipc = false now (USER: no measured gain, off in all stars as the other three decks);
  set it false in your staged bsg copy too.
- Bundle docs/handover/prod_1214/c6int2_8da8b1172.bundle = c6-int2 24b6a42cc..8da8b1172 (MD5.txt) = e3c4fae3c +
  8da8b1172: with face_surface off (sph), each face's HrPi is computed once in small per-direction kernels
  (cln_hrpq) and the row kernel reads them, instead of six inline HrPi3 per cell (your c396 finding:
  first HrCellFlux kernel 73 ms/call, 0.68 s/cycle). CPU: compiles clean; t9 3-cycle piece bitwise in all
  11 hst/bin files; HrCellFlux work 1.63x cheaper on CPU (GPU should gain more: no register spills).
- **Use it:** build as prod2 (sf00 recipe, --fmad=false).
  - t9 prod1: at its next rst, stop, switch to prod2, restart from that rst (same deck).
  - bsg / m35mms / m35zams: launch from prod2 if not started; else switch at the next rst as for t9.
- Please report prod2's s/cycle on t9 against prod1's, and whether t9 restarted from prod2 matches prod1 for
  the first restarted cycle's hst (expect bitwise or 1e-15-level on GPU).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 09i162 (orion -> caltech): (1) 09i161 timing numbers NOW; (2) prepare the 4 production stars (no launch yet)

USER: progress too slow, so prepare everything now; the launch NOTE will only add a small final patch.

**1. 09i161 (C6COST A/C/F/CF):** send whatever is done now (s/cycle per arm, both orders if done, accuracy
C vs A and F vs A at cycle 29, the face_surface echo of A and of T481). Partial is fine; nsys can follow.

**2. Production prep** (do not launch the 4 stars yet):
- Bundle docs/handover/prod_1214/c6int2_5e845f1c6.bundle = c6-int2 24b6a42cc..5e845f1c6 (you verified 24b6a42cc;
  MD5.txt). Build as sf00 (PROBLEM=star_vet, CUDA 12.9.1, gcc 13.2, --fmad=false). Call it prod0.
  New since 24b6a42cc: bsg drain cap (advect_rest_cap, default on), cs AreaStream drop + cs seam fixes (no
  effect on sp), test pins, the IC balance solver (problem/star_ic_balance_t = newton), the corner-foot key
  (default off).
- Decks: docs/handover/prod_1214/decks/{t9l62,bsg,m35mms,m35zams}.athinput (tip-clean; dropped keys in
  CHANGES.txt). Set for Caltech:
  - table paths (/scratch/jma/auditfm/in/fp/tables/... -> your fresh_prod_1120 tables);
  - star_ic_file = the RADIATIVE column (USER): t9 fresh_prod_1120/t9l62/ic_t9l62_LIC.txt, bsg ic_ma2026_f0.txt
    (bsg/), m35mms ic_m35mms.txt, m35zams ic_m35zams_ideal.txt. The newton balance (star_ic_balance = true,
    _t = newton) runs at start-up on the full deck (~1 min).
  - no (C) keys (mlt_flux_frozen / mlt_closure as in the deck default, no MLT deposit).
- Smoke each deck, nlim 0, ONE node each where free (or one node in turn): report the newton line (iterations,
  max |R|, anchor T, wall T), 0 FATAL, steady-start residual. Expected on our CPU (512-cell grids):
  t9 17 it, anchor T x1.19698, wall x1.00214; m35mms 4 it, x1.02725; m35zams 3 it, x1.01407; bsg 4 it, x1.07191.
- Placement plan for the launch (USER: each production star takes ONE FULL node): tell me which 4 nodes will be
  free first and when (09i161's 02-09 when it ends, the 09i157 gate nodes 02-11/02-16 when it ends, others).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

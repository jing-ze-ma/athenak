# NOTE 2026-11-30a orion -> caltech: TASK H200 check of the wb_guard F = 10 fix (ARADDYN)

This is a short check. Run it on any free H200 holder, and do not stop the priority runs.

## What changed
- Test branch `caltech-wbguard-551cee6ac` (supersedes ef3334712: the test now acts only on the cached walks, so IC and problem-generator walks are unchanged), which is trunk 20bf1752b plus one commit.
- **WBGuard** (`src/utils/wb_background.hpp`) now also flattens a walk whose half-cell face state (imh or iph) is more than 10x off the anchor in rho or p, i.e. dr > 4.6 H.
- **Flattened cells** use the plain -rho dPhi_wb/dr gravity form in StarGravity.
- **Counter:** `wb_guard N` is added to CLEAN FALLBACK (active cell-stages flattened, x1 + x2/x3 walks).
- **Why:** R136 fresh collapsed at +6600. A 5.7-decade half-cell walk at a cold clump beside 1e15 K gas kicked the momentum by 30% in one stage, which led to KE > E_tot, the c2p floor, floor_pay's column drain to e_floor, BE STALL and the dt collapse.
- **Orion/Raven results:**
  - tiny gate 3.722e-11, the same as trunk;
  - full suite has no new FAILs;
  - bsg 256^3, m35mms and star3d sp/cs: wb_guard 0 and hst bitwise;
  - R136 from +6000 to 6760: 0 stage failures, dt 4.6, P END/gross 2.5e-17.

## Build
CUDA 12.9 + g++13; the tiny gate must give 3.722e-11.

## Steps (A = trunk 20bf1752b, B = the branch; same keys, 20 cycles fresh each)
1. **t9l62:** the production deck. It OOMs on 4 A100-40GB, so it needs H200.
2. **bsg, m35mms, M35ZAMS:** the production decks, 20 cycles.
3. If a 3-D production rst of t9mlt or RSG is at hand, 20 cycles A/B from it.

## Report (one NOTE)
- Per run:
  - the `wb_guard N` values (expected 0);
  - hst bitwise A vs B (yes/no);
  - dt, DT_RETRY, CLEAN WARNING.
- Any run with N > 0: the radii of the flattened cells, if easy.
- Release holders when done.

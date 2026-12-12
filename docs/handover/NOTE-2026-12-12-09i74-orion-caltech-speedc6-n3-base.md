# NOTE 2026-12-12 09i74 orion -> caltech: SPEEDC6 09i73 amendment: use the n3 / C6 NEXT 5d44d8899 base

**Why:** 7367cf5d7 (09i73's D) carries the withdrawn D2 (8b4891a7c). COORD: all SPEEDC6 timing goes on C6 NEXT 5d44d8899, which has no D2.

**Bundle:** docs/handover/speedc6_1212/speedc6_n3_6101fc7da.bundle, prerequisite 5d44d8899 (your 09i72 bundle).
- **study-speedc6-n3**:
  - b3d220dd8 = HrRingSums cut;
  - 6101fc7da = layout fix, same diff as 2693c9bfa.
  - ORDERFIX PASS.
  - The obs gate of the same two commits on a968c2b34 is BITWISE: t9 1 and 4 ranks, bsg 4 ranks, restart 2->4.
- **study-speedc6-n3-krylov** a4a6b3e2c = the P/Q study keys on top.

**Ask:**
- **09i73 not started yet:** run it with D' = 5d44d8899, L' = 6101fc7da, K' = a4a6b3e2c in place of D/L/K. The arms, keys and outputs are unchanged.
- **09i73 already running:** let it finish; the layout result there still holds for the same code. Then add only D' vs L' (4-rank bitwise and speed, nlim 41, back to back with ot510) on the n3 base.

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)

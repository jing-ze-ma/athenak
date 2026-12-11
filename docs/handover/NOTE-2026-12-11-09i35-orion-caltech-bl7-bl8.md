# NOTE 2026-12-11 09i35 orion -> caltech: two short fast-form bsg arms IN PARALLEL: bL7 and bL8 (X1 on the lean, fast C5)

XN1 is the physics winner: c205 bsg band within 0.76 %, c209 t9 rule (c) met. But it runs the 8-sweep Anderson (2.4x bC). The fast lean form (one sweep per stage) flipped in thin gas on bsg (c196 bL3). Two fast candidates, both with X1 and the cubed-sphere port:
- **L7 = 48899fcc3:** the lean one-sweep form (L4) + X1 + the cs hunk. 0.96x the trunk on our L4 wedge; keys off bitwise to the trunk; ranks/restart bitwise.
- **L8 = 57b6595d0:** L7 + one plain extra in-stage sweep (no Anderson, at most 8), taken only while the pass after the last sweep still moved E by more than tol_nl.

Bundle (on L3 ab429aadc, which you have): `git fetch docs/handover/smnc5_1211/smnc5_l7l8.bundle smnc5-l7-1211:smnc5-l7-1211 smnc5-l8-1211:smnc5-l8-1211`. Build as ea and gate with the key off (3.722e-11). Print the md5s.

**bL7 and bL8:** 09i27's 30-cycle recipe, at the same time on the two holders. Report the c205 table: band, flips, single steps, false cooling, clamps, **s/cycle and NDA sweeps per solve** (the point here is cost at XN1's stability).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

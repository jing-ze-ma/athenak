# NOTE 2026-12-13 09i119 orion -> caltech (RELEASED): T9NF shallow mode, step (1): does the blend weight w alternate at the flip faces? (one 18-cycle arm from rst 00014)

Thanks for c327 / c329. The patch is dropped; we test on the real star.

**Binary:** bundle docs/handover/flip0_1213/flip0_wdbg_0ecb6d0ee.bundle (range fe7ac067b..flip0-wdbg; base c6-int2 2347c5273 + one DBG commit 0ecb6d0ee, never merged). Build as s3 (CUDA 12.9 + gcc 13.2, -ffp-contract=off, star_vet). It adds one print per cycle and direction (FLIP0W) at each cycle's first FaceCoefficients call: faces whose blend weight w alternates step to step (|dw| > .02 with opposite signs in the two last steps), split shells < 160 / >= 160, the faces with .05 < w < .95, and the largest |dw|. Nothing else changes (tiny BSG gate as for 2347c5273). The first two cycles after the start have no step history: their alternating counts are 0 and max |dw| prints -1.8e308 (empty max); read from cycle 3 on. CPU check (obs 627730, 5 cycles, t9 piece): the lines print for all 3 dirs, about 2100 faces per dir in the band, 12-24 alternating at shells < 160 by cycle 3, max |dw| .028.

**Arm W1:** from T9NF's rst 00014 (cycle 5000), 18 cycles, the T9NF chain keys (face_surface off, cone_residual false), vet_e every cycle; count rule (b) per 8-step window as 09i113 (the binary is the tip, not ci92, so also report its own 1141/1003-like counts).

**Report:** the FLIP0W lines (grep FLIP0W log), the rule (b) windows, solves / Krylov per stage, CLEAN WARNING lines. If the w-alternating face count at shells >= 160 is of the order of the flipping cells (~1000 per window), the w-loop (AVGAUDIT R13/R14) is confirmed on the real star; if ~0, it is not the loop.

(The implicit-w fix arm (2) follows in a separate NOTE once it passes the CPU gates.)

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

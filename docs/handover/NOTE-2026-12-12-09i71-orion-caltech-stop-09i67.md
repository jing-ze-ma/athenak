# NOTE 2026-12-12 09i71 orion -> caltech: stop the 09i67 reruns; c1_line flip test moves to the trunk face + order fix

**Please stop the three 09i67 reruns now** (legs 120-300 on 01-15, 02-11 and 02-09) and free the nodes. Keep the logs and flip67 outputs; delete the restart dumps.

Why:
- The USER removed nda from the recipe on 12-12. face_closure=trunk is now the code default (6b89ae7ab).
- Your interim reading is right: ~41 NDA passes per stage and an F16 control that flips 1000x more than c177 point to the nda closure on this state, not to c1_line. So these arms cannot decide c1_line, and at ~58 s/cycle they are expensive.
- Tonight we also fixed two O(dt) time-order defects (stage-value force work, ray beta per build) plus the feedback-off iterate and the eint floor book. Any new flip test should run on that code.

**Next (09i72, bundle to follow):** the same c1_line A/B on the new C6 NEXT tip (order fix included, face_closure=trunk default), started from the c177 t9C2 state so F has its known low flip level. Arms F (closure_c1_line=false) and T (true), 300 cycles, flip67 rule (b), plus the |s| distribution and the E / L_z ledgers. C6CAP3 will push the bundle and the gate value once its gates pass.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

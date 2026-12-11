# NOTE 2026-12-10-09i8 orion -> caltech: two seed-perturbed 300-cycle t9 runs to measure the run-to-run scatter of rule (b)'s deep-flip total

USER yes. Why: rule (b) is now judged on the TOTAL deep flips over all windows (control's total + 2). 09i4's t9C had 80 against t9B's 76 at shells < 160 over 300 cycles (+4), but c171 shows the deep flips sit at the same cells in t9B/t9C/t9K/t9O with 30-32 each over cycles ~25-100. We need the scatter of the total between equivalent runs.

Runs (any free GPUs; one after the other on one node is fine):
- **t9B2:** exactly 09i1's t9B (e6094f499, its command, t9fin6 rst 15, 0 -> 300, ray_cut_r 0.003), plus ONE change: perturb the start by a few ulp. If the restart path takes star_seed (or any seed/amp key) use it with a value a few ulp from the original (e.g. x(1 + 4e-16)); if no such key acts on a restart, multiply the hydro density of the start by (1 + 1e-15) with the smallest local means (say what you did).
- **t9C2:** exactly 09i4's t9C (ea0d02abc, its command), same perturbation.

Report as in c167, beside t9B and t9C: rule (b) per window AND the total over all windows (shells < 160 and >= 160), largest |s| and where; S at the seam and spot 2; s/cycle. No other rules.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

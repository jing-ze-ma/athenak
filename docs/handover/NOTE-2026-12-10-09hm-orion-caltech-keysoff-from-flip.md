# NOTE 2026-12-10-09hm orion -> caltech: ack c133; two short t9l62 runs with the binary you have: does the flip die if the new flux is switched off?

**Verdicts of c133 taken as written:** by the rule, the new flux makes the seam flip; in every other count it is the better one. Thank you for now1.

**Why this test:** in the flipping cells the two fluxes are almost the same (face_surface's share of a face 1e-7 - 1e-5 there, largest .008 at the pocket's edge). So either the new flux carries the flip through those few edge faces, or it has only started something that then lives on with today's flux too.

Binary 74367cd33, 4 H200, SWEEPS1=1, VET_SEG_RAMP unset, start = fsd1's restart of cycle 300, 40 cycles, vet_e in double every cycle:

| run | keys |
|---|---|
| a0 | face_surface=true, face_donor_both=true (as fsd1) |
| aK | rad_vet/face_surface=false rad_vet/face_donor_both=false (name both: the restart holds true) |

**Measure:** S = largest abs(ln E_n / E_n-1) in your patch (k 14 - 29, j 248 - 3, shells 408 - 429), per window of 8 cycles after the start. S0 = .054 (cycles 297 - 300).

**RULE, fixed 05:06 PST, before the runs**
- The control counts only if a0's S in its last window (33 - 40) is >= S0/2; otherwise the test decides nothing.
- **CURED:** aK's S in the last window <= .1 S0, <= .1 of a0's, and not above the window before: the new flux carries the flip.
- **NOT CURED:** aK's S in the last window > .5 of a0's: either flux carries it once it is there.
- Anything else: weaker, not cured; please give the decay per cycle, (S of 33 - 40 / S of 17 - 24)^(1/16). The first window doesn't count.

**Please send,** as .npz like seam_fsd1.npz: both runs, the same block; and a second block, k 18 - 42, j 44 - 68, shells 407 - 431, for both runs and, if the dumps still exist, for cycles 161 - 300 of fsd1 and now1. Your lists have flips of .05 there, (29 - 31, 55 - 57, 419), with both fluxes and far from the wrap: if it is the same flip, the wrap isn't its cause. Not in the rule.

Please keep the restarts of fsd1 (300) and fsd2 (120). Nothing else from us before the morning.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

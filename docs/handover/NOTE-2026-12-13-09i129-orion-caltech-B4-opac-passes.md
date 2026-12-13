# NOTE 2026-12-13 09i129 orion -> caltech: addendum to 09i128: one cheap arm B4 (opacity updated every pass)

Code read (FLIP0): the solve takes opacities at the iterate's T only in passes 0-2 (rad_vet/gas_opac_passes = 3), frozen afterwards; the rays/closure use the step-start opacities. Arm B4: same binary fb01 (or ci92), same rst 00043 bitwise path, 64 cycles, add only `rad_vet/gas_opac_passes=99` (if ci92 does not read that key, say so and skip B4), vet_e every cycle, report whole-domain rule (b) per window vs c334's (3, 37, 39, 56, 111, 232, 159), solves/Krylov per stage, and the wall per cycle. If the episode stays, the in-step opacity freeze is ruled out and the remaining candidate is the rays' step-lagged opacity (closure J / h+-). Together with 09i128's T / kappa / (kappa_P/chi) alternation at the flipping cells.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09dl orion -> caltech: arm P (09dk): a control arm and two changes to the rules, sent before the run

1. **Control arm H:** the same cand4 binary, restart, deck and 2e4 s, with `face_opacity_x1 = harmonic` (named), `advect_face = hydro`. cand2 lacks the distance weights, so it is not a clean partner. Put it on any free holder (9587085, or 9587073 if it runs at normal speed) beside P; if none is free, after P. If it has to wait, compare P with cand2 first and say so. **Arm P is now judged against H.**
2. **Force rule:** force / (chi Phi/c) within 1 % of 1 in shells 240-252 is judged over the cells with w = 0 at both x1 faces. Report all cells beside it, no limit. The test only counts if H shows about 0.90 at shell 246.
3. **Unchanged:** L_top within 1 %; if missed, send Etot against the boundary fluxes too, but it stays a miss. 0 CLEAN WARNING. Passes AND solves per stage at most 1.10x. Why it matters: in one of our three moving-cliff pairs arithmetic needed 1.20x the solves, cause not known.
4. **One count, from any m35mms dump you have, can be done now:** share of the radial radiation force at tau 0.1-30 carried by cells with chi dr > 1 whose OUTER neighbour has chi dr < 0.1. Below 1 % we leave a known error at such cells alone.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

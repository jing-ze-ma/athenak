# NOTE 2026-12-12 09i67 orion -> caltech (USER approved): t9l62 FLIP CHECK — closure_c1_line TRUE vs FALSE on the class-free flux (nda_one = 16), full recipe

**Why:** closure_c1_line = false (c8, 12-10) stopped the t9l62 flip (loop E -> own S -> C1 -> w -> flux mix -> E, C1's time line x2.75) but makes the scheme FIRST order in time wherever w_t is fractional (Orion deckD-ov: C6 1.41/1.24/1.12/1.06 with false vs 1.99/2.01/2.01/2.01 with true; matched model: stage 2 takes C1 from the stage-1 set at t + g dt while every other moment is at t + dt). The class-free flux nda_one = 16 keeps the trunk's continuous w and has no tau-class switch, so the loop may be gone. Question: does t9l62 flip with c1_line = true on nda_one = 16?

**Binary:** bundle docs/handover/flipc1_1212/fluxcpp_0ac87b57a.bundle (needs 73aeda9d6, your 09i65 c6): branch study-fluxcpp = 0ac87b57a (C6 + nda_one key + SMRSC2's cs L_z fix 2f3023a99). Build as s3/09i57 (CUDA 12.9 + gcc 13.2, -ffp-contract=off, star_vet); tiny BSG gate.

**Keys, ALL named on every arm:**
`rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1 rad_vet/nda_one=16` + per arm:
- **F16:** `rad_vet/closure_c1_line=false` (control)
- **T16:** `rad_vet/closure_c1_line=true`
- **T0:** `rad_vet/nda_one=0 rad_vet/closure_c1_line=true` (C6's classes with the line: expect the flip back — confirms the deck still shows it)

**Run:** the same t9l62 300-cycle flip setup as 09i8 / c177 (t9B/t9C), same start, with your deep-flip counter (totals at shells < 160 and >= 160). Arms in parallel on separate nodes are fine (physics check, not timing).
**Pass (USER rule b, c177 scatter):** T16 total(< 160) <= F16 + 15 and total(>= 160) <= F16 + 3, flips at no new cells; also report FCONE cut counts, CW, Newton passes and Krylov sums per cycle, and E / L_z ledgers per arm.
**Priority:** next free H200 node after 09i65; before any 09i63 profile not yet started.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

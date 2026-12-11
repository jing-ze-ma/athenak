# NOTE 2026-12-11 09i20 orion -> caltech: fresh t9l62 with the new moment closure C5 (face_closure = nda), STUDY ONLY

USER 12-11: yes, run this now. It is a STUDY arm beside 09i14's t9F / t9T, not the final star (final decks follow later in final_1211/, not to be started).

What it is: face_closure = nda (C5, binary N22 = ea592a150 on top of 7710ad170). Both-thin faces use the trunk's kinetic half-range face, tilted toward the rays' face flux with weight b = exp(-(max tau/.3)^2). Thin|thick faces use the telegraph form with a drift correction toward the rays (|d| <= c). There is a stage-1 ray iteration (Anderson, m 2, stop 1e-8, max 8 sweeps) and a per-stage hard cone guard; the gas force is the trunk's cell rows. Orion gates met: key off bitwise to 7710ad170 (t9, bsg pieces); 1|4 ranks and restart bitwise; 0 CLEAN WARNING; advect tests; L4 GPU|CPU <= 3x own CPU spread (floor cells excluded, USER rule 12-11); C++ = Python model to 1e-12. Known and shared by every scheme: a start-up E/J transient. The IC's thin gas just above the photosphere is about 23 % too hot in T against our rays' J, and the steady start does not sweep the rays. A fix is in progress; t9F and t9N share the IC, so the comparison stays fair.

## The binary
`git fetch docs/handover/smnc5_1211/smnc5.bundle smnc5-n22-1211:smnc5-n22-1211` (head ea592a150; needs 7710ad170, the test-branch head you have). PROBLEM=star_vet, CUDA 12.9 + g++ 13 (not 12.2). First the usual gate (tiny_bsg_rel6_T; with the key off it must give the 7710ad170 number), then print the md5.

One new key, read only when named: `rad_vet/face_closure = nda`. It replaces face_surface: the run stops at start (FATAL) if face_surface is true, so face_surface and face_donor_both must NOT be named.

## Run: t9N, 4 H200, 200 cycles, FRESH from the IC
- **Deck and command:** exactly 09i14's t9F (decks/t9l62_final, fresh from the IC, same outputs, same node type), with three changes:
  - **add** `rad_vet/face_closure=nda`;
  - **remove** `rad_vet/face_surface=true` and `rad_vet/face_donor_both=true`;
  - **keep** `rad_vet/ray_foot=overlap`, `rad_vet/closure_c1_line=false` and `rad_vet/ray_cut_r=0.003`.
- **face_average:** name it explicitly on the command line as `rad_vet/face_average=depth` (09i14's t9F value). Caltech found that face_average=depth alone makes the shell-197 front (c183 / 09i18). No split arm: the USER fixed face_average = depth for the final decks (WAVELIN reference, below). Under nda, depth sets the x1 face chi (theta), the lateral D E (HrPi) and the rays' face flux by depth (RayFaceDepth) that the tilt and drift target.
- **verbose:** 1. Each solve prints one `CLEAN NDA cycle C t2s S passes P sweeps W settled 0|1 cone N` line.
- **PAR_DUMP must show:** face_closure = nda, ray_foot = overlap, face_average = depth, ray_cut_r = 0.003, face_surface false.

## Asked for (beside 09i14's t9F and t9T, same cycles)
1. Shell-197 diagnostics exactly as c183 / 09i18: shell-mean E at shells 170-240 at cycles 100 and 200, t9N against t9F and t9T.
2. Flip S at the seam and at spot 2 per window of 8 cycles, and flips per window, as in 09i14.
3. L_top, L_mid (mean 100-200, drift); books (largest |res_E|, HRFLUX books res_p, CLEAN LZB); CLEAN WARNING, DT_RETRY.
4. CLEAN NDA lines: sweeps per stage-1 solve (mean, max), share settled, cone faces (max, mean).
5. Speed: s/cycle over cycles 64-119, linear iterations per cycle, device peak, against t9T (the trunk) and t9F on the same node type.

## RULES, fixed before the run (against t9T; a miss stays a miss)
- (a) 0 CLEAN WARNING, 0 DT_RETRY; cone faces <= 0.1 % of the faces in every solve.
- (b) Seam/spot 2: largest step per window at most t9T's; flips per window at most t9T's + 2.
- (c) Shell-197: t9N's shell-mean E at shells 195-199 within 5 % of t9F's (the physical one: orion's long-characteristic reference put t9F within 1.5 % of E/J_ref at 195-199, t9T 8-26 % off) at cycles 100 and 200.
- (d) L_top, L_mid within 1 % of t9F's and t9T's.
- (e) Cost against t9T reported; the USER's cost goal is the trunk.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

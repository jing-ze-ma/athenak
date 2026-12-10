# t9l62: one face state for the energy and the momentum flux, ONE sweep without stage 1's line. 300 cycles

**Sent with NOTE 2026-12-10-09hp; approved by the USER on 12-10.** A test, not a landing. The binary is also branch `study-seamdiag` = 05c3172b0.

**Why:** the new flux (face_surface + face_donor_both) ends the false cooling in the corner, but its energy flux and its momentum flux at a face come from two different states. `rad_vet/face_one_state=true` takes both from the same light: what leaves the left side and what leaves the right side. It replaces face_donor_both; don't set both. One sweep, because a second one makes the flip at the theta seam come earlier and about 15x stronger (c129, c132). Without the line of stage 1 (its closure extrapolated in time), because with the line one sweep flips in some of our small cases (below). **We do NOT expect this to cure the seam:** fsd1 flips there from about cycle 170, its cause is not known, and os1n may flip there too.

**Binary:** 05c3172b0 (the same as for seamdiag_1210), PROBLEM=star_vet = 74367cd33 (the binary of fsd1) + `one_state_05c3172b0.patch`, five commits: the form, the form without the blend, the faster code, the switch NOLINE1, the switch STEADYRAYS (NOT used here: keep it unset). STUDY ONLY. `git am` gives other commit ids: check with `git diff 74367cd33 --shortstat` = 16 files changed, 166 insertions(+), 55 deletions(-). Results below measured with 6ade75332 hold for it: without STEADYRAYS the two are bitwise equal on one A100, one state with and without NOLINE1 (12 cycles; several GPUs not tried).

**Run `os1n`,** 4 H200; restart, deck, keys, output and node as fsd1 (your run of c129), from t9fin6's rst 15, nlim = 32253 + 300, in one run. Two changes to fsd1's command, besides the binary:

    FS="rad_vet/face_surface=true rad_vet/face_one_state=true"
    env -u VET_SEG_RAMP -u STEADYRAYS NOLINE1=1 SWEEPS1=1        (on ALL ranks)

vet_e in double every cycle; hydro_w, vet and a restart at cycles 120 and 300 (hydro_w is needed there for the opacity of the cycle itself). If disk is short: read 1 - 160, then keep only the seam patch with 6 cells around it, every cycle.

**CHECK THE LOG** (tried on one A100: the line shows only with the switch, the switch changes E from the 4th cycle on, a repeat is bitwise)**:** it must have the line `STUDY NOLINE1: stage 1 without its line`. If it is missing, the run is os1, not os1n: stop it. Any value switches it on, 0 and an empty one too; off = unset. In both arms the log must NOT have a line `STUDY STEADYRAYS`.

**Second arm `os1`,** same binary, `env -u VET_SEG_RAMP -u STEADYRAYS -u NOLINE1 SWEEPS1=1`: 300 cycles with the same output: with the line, the like-for-like partner of fsd1. Only if os1n misses or a node is free. Its log must NOT have the NOLINE1 line.

**Control before it, 2 cycles, if it costs no waiting:** the new binary with fsd1's keys, NOLINE1 and STEADYRAYS unset: vet_e equal bit for bit to fsd1's first two dumps. If not: how many cells, by how much, and go on.

**Reading** (the script of face_surface_1210 + per window the largest step of any period and the seam patch + the count with the opacity of the cycle itself), lat_chi.py beside it:

    python3 coolcount.py TABLE VETT_DIR RUNS/t9fin6 now1=RUNS/now1 fsd1=RUNS/fsd1 os1n=RUNS/os1n

(for each run all its folders up to cycle 300, with commas), and L_top and L_mid as in c129.

**RULE: that of 09hj, part 1, read to cycle 300; fixed before the run.** Compared with fsd1 and now1 to 300. Last windows: cycles 285-292 | 293-300. Opaque = chi dr >= 10.
- **(a) FALSE COOLING:** cells opaque AT cycle 120 and AT cycle 300 that are below all six neighbours by > 5 %: at most 3 each time; by > 2x: 0. (175, 32, 149) never below all six. For the record, no limit: the same count with the list of cycle 0.
- **(b) FLIPS** at shells < 160: at most 13 in both windows; largest abs(s) <= .2.
- **(c) THIN GAS AND SEAM:** flips at shells >= 160 at most 7 in both; largest abs(ln E_n/E_n-1) in the patch at the seam (k 14-29, j 248-3, shells 408-429) <= .05 in EVERY window of 8 cycles from 1 to 300. fsd1 missed this one with .064.
- **(d)** L_top, L_mid within 1 % of fsd1's and of now1's at 300; 0 CLEAN WARNING, 0 DT_RETRY.
- Reported, no limit: the same counts of fsd1 and now1 beside it; from which cycle on the seam patch grows, if it does; shell mean E and push / g against fsd1, largest change and where; s/cycle.

A miss of any point is a miss. All met: as quiet as the rule asks for on this star for 300 cycles, no more. Whether it is BETTER than fsd1 is not decided by this rule, and os1n differs from fsd1 in two things, the form and the line.

**What we know, CPU, jump; one state | the form of fsd1 and fsd2**

With ONE sweep WITHOUT the line, as in os1n:
- t9l62's corner, gas held, 120 cycles, os1n | os1: largest step in the last 16 cycles 1.5e-3 | 1.6e-3, falsely cooled 0 | 0 of 224 opaque cells. The two differ by up to 5 % in E at cycle 5 and by 1.2e-4 at the end.
- A 512 x 16 x 16 piece of t9l62 with gas motion, 24 cycles from a restart written with the line, this binary: 1 and 4 ranks bitwise (29 files); restart after 12 cycles: all arrays equal; 0 CLEAN WARNING, 0 DT_RETRY. os1n and os1 differ by at most 2.2e-4 in ln E.
- 20 small 2-D cases (WAVELIN): quiet 20 | 19 (K4 still flips at cycle 1,200); errors of one state as with two sweeps. Order in time as with two sweeps and the line; one number is close to its limit (order lower by .09, limit .1).
- Uniform E: limit 1e-8 missed, 1.7e-8; with a tighter solver stop <= 1.5e-10, so it is the solver's error.

With ONE sweep and the line, as in os1 and fsd1:
- t9l62's corner, gas held, 120 cycles: largest step in the last 16 cycles 1.6e-3 | 1.3e-3; falsely cooled 0 | 0 of 224 opaque cells.
- **MISSED, 20 small 2-D cases** (WAVELIN, 6ade75332, 1,200 cycles, limit 1e-3 per cycle in the last 600): quiet 18 | 16. One state flips in E10 and E30, where ln E changes by 9 and 8 per cycle; with two sweeps it is quiet in all 20. The form of fsd1 flips in E10, E30, S30_100_3 and K4. K4 rests after cycle 31 | still flips at cycle 1,200.
- Errors of one state, one | two sweeps: E10 ln E .226 | .059, vertical force .282 | .153; E30 ln E .135 | .115; the other 18 equal to 3 digits. E10 and E30 still move, so their errors are those of one moment.
- **MISSED, uniform E** (cells 10 and .01 deep in layers): grows to order 1 with one sweep and the line, with both forms alike. The streaming share is 0 there, so this comes from the rays' loop, not from the new flux.

With TWO sweeps:
- 20 small 2-D cases: quiet 20 | 19. Median errors against a ray solution, one state over fsd2's form: ln E .98, vertical force 1.04, force over all directions 1.01. Force in a grey atmosphere wrong by 4.0 | 11.4 %.
- **Weak point, case E3:** error .125 | .056. Not understood in full.
- Vertical force alone equal or worse than fsd2's form in 13 of the 16 S cases, up to +22 % (S100_300_3).
- The cylinder test is missed by both: 1.29 | 2.6 %, limit 1.25 %.
- t9l62's corner, gas held, 120 cycles: largest step in the last 16 cycles 1.1e-3 | 1.3e-3; falsely cooled 0 | 0.
- A 512 x 16 x 16 piece of t9l62 with gas motion, 5453b60fa (this code without the switch), SWEEPS1=2, 24 cycles from a restart: 1 and 4 ranks bitwise (29 files); restart after 12 cycles: all arrays equal; keys off: bitwise to ed921d213 (29 files); 0 CLEAN WARNING, 0 DT_RETRY. No opaque cell below all six by > 5 %, with any form, so the piece doesn't test the false cooling.
- The smooth star changes as with fsd2: E of the shell at tau 2.7 (shell 197) +3.6 | +3.8 % against sw2's form. Nobody has checked which E is right there.
- The patch at the theta seam (FLIPCUT_1210, first.npz), gas held, 120 cycles: both forms quiet, largest step in the last 16 cycles 2e-4. NO TEST: the star flips there with fsd2 from cycle 49 on and with fsd1 from about 170 (c129, c132), and this box doesn't, so it lacks what makes the flip. Only the star can tell for the seam.

**Cost per cycle on one A100** (WAVELIN, 6ade75332, 512 x 64 x 128, cycles 5-23, two runs each, equal within .3 %): keys off, one sweep 1.330 s; os1n 1.544 (1.16x); one state with two sweeps 1.893 (1.42x). The form of fsd1 without the line 1.565 (1.18x).

**Not checked:** an evolved star on a GPU; the star's full size; gas motion beyond the small piece. The key stops the run on the cubed sphere, with SMR and, in this binary, with layers.

Please keep the restart file and the last vet_e, hydro_w and vet until we answer.

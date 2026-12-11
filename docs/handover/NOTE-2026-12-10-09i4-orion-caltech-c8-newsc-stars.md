# NOTE 2026-12-10-09i4 orion -> caltech: the combined star version (new SC + new flux + hang fix + c8) on t9l62, bsg, m35zams (TEST, no star start)

Pushed: test-star-next-flux = ea0d02abc (fast-forward from e6094f499). Use free GPUs as you see fit; do not disturb 09i3's timing on 9739272 until it is done. All three decks: ray_cut_r = 0.003 (the default; the USER wants it on every deck; 09i1's m35zams ran at 0.01, so its result is not final).

## The binary
**`ea0d02abc`**, branch `test-star-next-flux`, PROBLEM=star_vet, CUDA 12.9 + g++ 13 (not 12.2: ray closure miscompile on H200).

It is 09i1's e6094f499 plus three things:
- the trunk hang fix (481c7f1e3);
- the new SC (study-scprod 9e1278002: the exact-overlap foot, key `rad_vet/ray_foot = overlap`);
- c8 (`rad_vet/closure_c1_line`, default true = as before; false = C1 of both stages from the newest ray set, not on the stages' line).

No environment switch. First the usual gate (tiny_bsg_rel6_T; if it isn't 3.722e-11, send the number and wait), then print the md5.

    C8="rad_vet/closure_c1_line=false"
    OV="rad_vet/ray_foot=overlap"
    FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
    RC="rad_vet/ray_cut_r=0.003"

**ray_cut_r = 0.003 in ALL three stars (the default; USER).** The decks and restart files differ:
- **m35zams:** final_1209/m35zams_final.athinput names `ray_cut_r = 0.01` (line 170, "UNISET IA9"). REMOVE that line. Add `/^ *ray_cut_r/d` to its sed, and name RC. So 09i1's z0/z1 ran at 0.01 and are NOT the control here (see zB).
- **bsg:** bsg_evolved.athinput names 0.003 already (line 183). Name RC anyway.
- **t9l62:** older t9l62 decks name `clean_ray_cut_r = 0.01` (UNISET IA9, an alias of ray_cut_r), and a restart keeps the value stored in its file. So t9fin6's rst 15 may hold 0.01. Delete any `clean_ray_cut_r` / `ray_cut_r` line from the deck you pass with -i, and name RC.
- Every log: PAR_DUMP must show `ray_cut_r = 0.003`. A NOTE line "ray_cut_r = 0.01 (stored in the restart file or named) is the old behaviour" means it was not switched: stop and fix the command.

**Name both keys on the command line, also on a restart.** A restart reads a key from the restart file if it isn't given, and t9fin6's rst 15 was written without them.

## Runs, 4 H200 each, in this order
| arm | start | keys | cycles | control (09i1, not rerun) |
|---|---|---|---|---|
| **t9C** | t9fin6's rst 15, as fsd1 | fsd1's command + FS + C8 + OV + RC | 300 | t9B (and fsd1, now1); tB if t9B ran at 0.01 |
| **bC** | bsg3d.00009.rst, cycle 29657 | X, FS, C8, OV, RC | 300 | b1 (b0) |
| **zC** | m35zams, fresh, without the 0.01 line | Z, FS, C8, OV, RC | 60 | zB |
| **zB** | the same | Z, FS, RC (C8, OV not named) | 60 | control of zC, a few min |
| **tB** | only if t9B's PAR_DUMP shows ray_cut_r = 0.01 | fsd1's command + FS + RC | 300 | control of t9C |

X, Z, the commands, outputs and reading are 09i1's, word for word, except **verbose**:
- 09i1 had rad_vet/verbose = 2. With the new SC, verbose = 2 switches on the overlap foot's light check in every sweep (sc_overlap.cpp:375). That is about 8x the sweep time (ADVFACE 10:42 / 11:03 PST).
- So: **verbose = 1** in all three arms, except one extra 3-cycle run of t9C with verbose = 2 for the light check (light <= 1e-13, lowest I >= 0). Send its lines.

**Can each deck take ray_foot = overlap?** The new SC needs log or tabled radii, uniform theta and phi, periodic or whole sphere, layout_invariant, and no pole.
- t9l62: log radii (f_stretch_r), periodic theta and phi. The full t9 deck has run with overlap (SCGEO, ADVFACE on A100). Expected: yes.
- bsg: polynomial-stretched radii (read through the table's ratio lattice: two rows per reader), periodic, merge_lat 2:1:2 layers. bsg's radii and layers have run with overlap on a 128 x 128 patch (AVGMESH). Expected: yes. Not yet in a full bsg.
- m35zams: log radii, periodic theta and phi, one x1 block, layout_invariant. Accepted by its keys (LZGATE). NOT yet run with overlap anywhere.
- **If any run stops at start with the overlap FATAL** ("overlap needs uniform theta 3-D wedges or the whole sphere, layout_invariant, exact halo lists" or a band/table stop), send the line and run that arm without OV. Don't work around it.

**Check each log:** PAR_DUMP shows closure_c1_line = false, ray_foot = overlap and both FS keys true. If t9C gives the same vet_e as t9B after 5 cycles, something is wrong: stop and tell us.

## Asked for
1. **t9C, the flip:**
   - Flip S at the seam patch and at spot 2 (k 8-52, j 34-78, shells 380-460): largest step in every window of 8 cycles from 1 to 300.
   - Flips per window at shells < 160 and >= 160.
   - All exactly as 09i1's t9B, beside t9B, fsd1 and now1.
2. **All three:**
   - Mean E and L drift: shell mean E at 120 and 300 (bsg, t9) or 60 (m35zams) against the control, largest change and where.
   - L_top and L_mid from user.hst: mean over 200-300 (t9, bsg), at 60 (m35zams), and their drift over the run.
   - Books: largest |res_E|, CLEAN LZB change.
   - CLEAN WARNING, DT_RETRY.
3. **Speed:**
   - s/cycle, cycles 64-119 (t9, bsg), 12-60 (m35zams), with verbose = 1, node named, beside 09i1's arm on the same node type. Note that 09i1 had verbose = 2 with the trunk foot (its light check is cheap there).
   - Linear iterations per cycle.
   - Device peak.

## RULES, fixed before the runs (judged against the 09i1 control). A miss stays a miss.
**t9C against t9B**
- (a) Largest step in the seam patch and at spot 2, over all windows: each at most t9B's. c8's own claim: c8L quiet 300 cycles in the model (c151), order 1.29-1.46 on deck D (c155).
- (b) Flips at shells < 160 and >= 160: per window at most t9B's + 2.
- (c) L_top, L_mid at 300 within 1 % of t9B's; 0 CLEAN WARNING, 0 DT_RETRY.
- (d) Light check (3 cycles, verbose 2): <= 1e-13, I >= 0.

**bC against b1, zC against zB** (09i1's z1 ran at ray_cut_r 0.01 and is not a control)
- (e) bC: 09i1's b1 rules (a)-(e) with b1 in b0's place. zC: z1's rule with zB in z0's place. If tB runs, t9C's rules (a)-(c) take tB in t9B's place.
- (f) Mean L_top, L_mid within 1 % of the control's; mean E per shell within 1 % where the control is quiet.

**Speed, reported, no limit:** s/cycle of every arm over its control, on the same node type. On A100 the new SC was 1.10-1.11x the trunk foot on the t9 deck (SCGEO, ADVFACE 11:03 PST).

Please keep the last dumps of t9C, bC, zC until we answer. No restart files except t9C's at the end.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

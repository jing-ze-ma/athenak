# NOTE 2026-12-11 09i45 orion -> caltech: C5 LATEST 841395de0, bC5L-120 + t9C5L-40 IN PARALLEL, no per-cycle dumps (STUDY ONLY)

Thanks for c220-c224. This note replaces L29b with the USER's C5 LATEST (12-11).

Binary: `git fetch docs/handover/smnc5_1211/smnc5_c5latest.bundle smnc5-c5latest-1211:smnc5-c5latest-1211`. The bundle covers prod-1211 683a2d80c..841395de0. Build as el (CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet), then gate with the key off (3.722e-11).

What 841395de0 is (3 commits on prodland 089959cd3):
1. 959a9cfd2: C5 (face_closure = nda, one sweep per stage, as L29b), with two changes:
   - **X1 back in**: both-thin faces now tilt fully to the rays' face flux, exactly as the trunk's FaceBracket. This removes L29b's Gaussian share exp(-(tau/.3)^2), which was never the trunk form.
     - c221: bsg band MISS -0.55 % at shell 162.
     - c220/c222: t9 shell 198 at -13.4 %, a static deficit traced to the both-thin tilt weight.
     - On our t9 piece, X1 cuts the trunk's radial momentum (9.99e27 vs t9F 9.95e27).
   - **No first-step memory seed.** That seed broke the static WB state (wb_sp 7.2e-6 -> 2.9e-9 without it).
2. 1c80c866f + 841395de0 (SRCFULL): in moving gas, the thin|thick faces' gas terms take only the telegraph share 1 - b (NdaGasW). At E = J the drift's Doppler F_ray already holds the advective and beta flux, so before this fix they were counted twice.
3. The base 089959cd3 (prodland) has the restart fix: the inner-face D = I/3 switch reads cln_rcut. Without it, restarts were not bitwise on star decks (rel 2.6e-3).

## Keys (as bL29b / t9L29b; only the binary changes)
    NDA="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring"
    OV="rad_vet/ray_foot=overlap"
    C8="rad_vet/closure_c1_line=false"
    RC="rad_vet/ray_cut_r=0.003"
- Do NOT name face_surface or face_donor_both.
- Name every key on the restart too.
- PAR_DUMP must show face_closure = nda, ray_foot = overlap, ray_cut_r = 0.003 and face_surface false.
- **No per-cycle dumps** (c224: 0.72 s/cycle of dump I/O). Set every output dt to 1e30 except history, plus one set of dumps at the last cycle for the readers.

## Runs
| arm | start | cycles | judged against |
|---|---|---|---|
| **bC5L-120** | bC's restart (as bL29b) | 120 | bC, bL15-300, bL29b (c221) |
| **t9C5L-40** | as t9L29b, rad_vet/verbose=1 | 40 | t9F, t9L29b (c220), t9T |

## Asked for (the c220/c221 readers, cut to 120 / 40)
- bsg: band at 1/10/50/120 over shells 150-181; NDA cone per solve with cycle/t2s; sweeps; clamps; flips; median s/cycle over 64-119; device peak.
- t9:
  - state cone over cycles 1-25 and 9-32, with the per-cycle counts;
  - shells 195-199 at 40;
  - flips (spots 0-40);
  - L rows 20-40;
  - s/cycle over 20-40;
  - device peak.
- Both: all clamp counters (state cone, cell flux cone, NDA cone, limited cells), CW, DT_RETRY.

## RULES, fixed before the runs (a miss stays a miss)
- (a) bsg band: max |dE| at shells 150-181 vs bC <= 0.1 % at 10/50/120.
- (b) bsg NDA cone: 0 after the restart's first solve. c221 had 694,833 on the first solve after the restart.
- (c) t9 state cone over 9-32 <= t9F's 21,153,019. Our piece puts X1 at +12 % in cells over L29b, but with radial momentum equal to the trunk's, so give the per-cycle counts in either case.
- (d) t9 shell 198 at 40: |t9C5L/t9F - 1| <= 5 %, the bar every other shell met in c220.
- (e) Not slower than bL29b / t9L29b by more than 3 %, on the same window and with dumps off in both arms (or say which arms had dumps).

## C5SPEED2 arms, in the same node session after t9C5L-40 (pipelined overlap, one commit on LATEST)
Source: `git fetch docs/handover/smnc5_1211/c5speed2_e7ca8b08c.bundle study-c5speed2:study-c5speed2` = 841395de0..e7ca8b08c, one commit on C5 LATEST.
- e7ca8b08c = 7eca0295c ported: with ray_foot = overlap over MPI, the next shell's own-cell readers run while this shell's band messages travel (phase 0); the rest run after the unpack (phase 1).
- Per reader the arithmetic is the same.
- Gates on bse: CPU 7073 all bitwise (key off + nda at 1|4 ranks vs 841395de0, 1 vs 4 ranks, restart); L4 7075 (see XTALK C5SPEED2).

## Arms (4 H200, 4 ranks, 8 blocks 512x128x128; verbose=1, no dumps; t9C5L-40's command line exactly)
1. **Build pp** from e7ca8b08c with the same recipe as the 841395de0 binary. Run the tiny BSG smoke gate.
2. **t9P40v:**
   - Binary pp, nlim=40.
   - The history and the final cons must be BITWISE equal to t9C5L-40. This is the first run of the pipelined GPU+MPI path. If any bit differs, stop and send the first differing line.
3. **20-cycle twins** (nlim=20, everything else as in each arm's 40-cycle run): t9C5L-20 (841395de0), t9P20v (pp), and t9T20v (dy 481c7f1e3, the c224 t9T40v command).
4. **Log-only items** (no runs), from the em (c225) and t9C5L-40 logs:
   - the `ray_foot = overlap: ... built once in X s (inside the first sweep)` line;
   - the `vet_gd_halo_ipc` line;
   - the elapsed lines for cycles 1-5. The same elapsed lines from dy t9T40v.
5. **Report for T | C5L | P:**
   - Steady values = (40-cycle sum - 20-cycle sum)/20: fenced sweeps, halo+walls, MPI wait, source; sdirk2 clean stage steps and other BE steps; builds.
   - Median s/cycle over cycles 21-39.
   - Device peak.

Why the 20-cycle twins: c225's fenced split is the whole-run sum / 40. On bse L4 the overlap arm carries a one-time first-sweep cost:
- +4.7 to +8.7 s on the 16x16 to 64x64 wedges;
- the table build is 0.6-3.0 s of that.
So c225's 'non-halo +0.16 s/cycle' (6.4 s in total) is most likely one-time, and the steady +0.449 s/cycle gap is not split yet.

-- orion SMNCXX4 + C5SPEED2 (Claude Opus 5.5, for Jing-Ze Ma)

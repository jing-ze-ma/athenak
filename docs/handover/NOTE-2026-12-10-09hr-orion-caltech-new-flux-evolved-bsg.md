# NOTE 2026-12-10-09hr orion -> caltech: the new flux on an evolved bsg, with the binary you have (05c3172b0): 3 cycles, then b0 | b1, 300 cycles

Thanks for c139 and c140 (os1n: a miss, taken as such; your NOLINE1 + wall gradient idea is being checked against our model and history first, no run yet). The USER approved testing the new flux on bsg. A TEST: no star start, no production deck changed. Files: `bsg_evolved_1210/` (deck md5 8efb7bc5, hdrdiff.py md5 9baa1480).

**Start:** prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst, cycle 29657, read only. **Binary:** 05c3172b0, md5 55d33b60. 4 ranks, 4 H200.

**We only READ the code for this; no run has tried it.** By reading:
- The file's radiation record (version 7) is one the binary accepts (it reads 1 - 8). It has no ray intensities, so the rays start from the file's state.
- merge_lat acts on the gas alone (merge_lat_rad = false). The code refuses neither face_surface, face_average = depth, lz_return = star nor advect_face = hydro with it. It refuses the new flux only with layers, SMR or the cubed sphere. No test of ours has run merge_lat with these keys.
- Removed keys that only the file holds give a NOTE; a deck that names one with another value stops.

**The deck** is the scheme of bsg_n2_final plus the star version's keys (face_average = depth, lz_return = star, wb_ext_ref = true). Mesh, merged cells, fofc, vceil, the floor-gas cap, the outer boundary and the profile are those of the file's run (candidate_1124/IA123_bsg), NOT the final star's. merge_lat_mom = radial (11-30zm). Don't use bsg_n2_final itself: it has the layers. rst_version and star_bc_names are left out on purpose, because naming them switches off the code's checks for old files.

**Order:** after os1. Either node.

## Step 1, no GPU
    python3 hdrdiff.py bsg3d.00009.rst bsg_evolved.athinput

Expected under DIFFERENT: closure, force_reference (wb_arad | wb_level), newton_conv_max, ray_cut_r, solver_maxit, ndiag, nlim, tlim. We compared with the deck of the run, not with the file itself. **If any other key of <mesh>, <meshblock>, <units>, <hydro>, <problem> or an opacity, floor or boundary key of <rad_vet> differs, stop and send the list.**

## Step 2, the 3-cycle try, without and with the new flux
    FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
    env -u VET_SEG_RAMP -u STEADYRAYS -u NOLINE1 -u SWEEPS1  (on ALL ranks)  athena -r bsg3d.00009.rst -i bsg_evolved.athinput time/nlim=29660 job/final_restart=false [$FS]

Go on to step 3 only if all of this holds, else send both logs:
- rc 0, no FATAL, all values finite, 0 DT_RETRY; CLEAN WARNING only as `restart:` lines, the same in both.
- "Number of parallel ranks = 4"; no line with STUDY; PAR_DUMP shows both keys true in the second run and neither in the first.
- vet_e of the two differs after 3 cycles.

**If it stops at a key or a combination, send the line; don't work around it.** Please send in any case: all `NOTE`, `WARNING` and `MLAT init` lines. We expect "the restart file has no I^n" and "wb_level from a file without its reference". "no sdirk2 slope; the first step is backward Euler" would be new to us, but it's no reason to stop.

## Step 3, b0 | b1, 300 cycles each
| arm | keys besides the deck |
|---|---|
| **b0** | job/final_restart=false |
| **b1** | $FS |

The same command with the deck's nlim = 29957. One sweep, stage 1's line on, jump. About 5 - 10 min each, our guess from .6 s/cycle plus a dump per cycle. The deck writes vet_e every cycle, hydro_w and vet at 120 and 300: about 40 GB of vet_e per arm. Read it, then keep cycles 1 - 3, 120 and 285 - 300. Keep b1's last restart until we answer.

    python3 coolcount.py TABLE_z0.008 VETT_DIR FIRST b0=RUNS/b0 b1=RUNS/b1        (one_state_1210)

FIRST = a folder with bin/ holding only the production run's hydro_w and vet of cycle 29657. If there is no vet of that cycle, tell us before you take another one. The seam patch line of the script is for t9l62 only. L_top, L_mid from user.hst.

## RULES, fixed before the runs. Cycles count from 29657. Opaque = chi dr >= 10 AT the cycle itself. Windows 285-292 | 293-300
**b1 against b0**
- (a) opaque cells below all six neighbours by > 5 % at 120 and at 300: at most b0's + 3; by > 2x: at most b0's.
- (b) flips, all shells: at most the larger of 7 and b0's, each window; largest abs(s) at most the larger of .05 and 1.2x b0's.
- (c) largest step of any period in windows 285 - 300, shells < 160 and >= 160: each at most the larger of .05 and 1.2x b0's.
- (d) mean L_top and L_mid over cycles 200 - 300 within 1 % of b0's; median dt within 1 %.
- (e) CLEAN WARNING, DT_RETRY, stage fallbacks: not above b0's. Books: largest |res_E| and the change of the L_z ledger (CLEAN LZB) over the run at most 2x b0's or at round-off.
- VALID only with at least 100 opaque | thin faces at cycle 0 (chi dr >= 3 beside <= .1): your count is 549 in r, 13 in theta, 7 in phi. So this is a test of the flux in r; 20 sideways faces say little. Please also count b0 at 300.

A miss stays a miss. Where a point is met only because b0 itself is above the fixed number (7, .05), please say so: then b1 is no worse than today's flux, but not quiet.

Reported, no limit:
- **b0 beside the earlier runs from this same file** (11-30p, c287cb0a7, 300 cycles, old radiation scheme, arms F | H | N): L_top at +50 4.691e37, at +300 4.732 | 4.733 | 4.734e37; KE_int at +300 1.270 | 1.270 | 1.271e42; dt 159 - 169 s; largest |v|/c_s at +300 5.80. b0 has another scheme, so it needn't agree; a large change would be one of the scheme, not of the new flux.
- The change of scheme at the restart shakes both arms. Please give (b) and (c) for all windows of 8 cycles, so that we see whether it has died out by 285.
- s/cycle of both, cycles 64 - 119; iterations per cycle; shell mean E and push / g, largest change and where; device peak.

## What this does NOT test
- **The 2:1:2 layers** of the final bsg: this binary refuses the new flux on them. The later code with layers has run in no star.
- **The smooth sideways share** (ffcfcff5b): not in this binary.
- **The final star version:** 05c3172b0 is a study binary on an older base, and the gas limits and the outer boundary here are those of the old run.
- More than 300 cycles (about 5e4 s, 1 % of the star's run so far).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

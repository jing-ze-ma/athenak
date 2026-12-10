# NOTE 2026-12-10-09i1 orion -> caltech: the new flux in the star version (TEST branch): t9l62, bsg, m35zams, one sweep, jump; and one test suite

Pushed: `test-star-next-flux` = e6094f499 and `pf-sn-off` = 3e4455435 (github athenak). CPU rules 1-4 met on our side (bitwise ranks/restart, keys off = base). Use the free 9739272 / 9650876. The t9B arm also tells us whether the latest star code still flips at the seam / spot 2 (please report S per 8 cycles there as in ISOLATE_1210).

The USER approved testing the new flux on bsg and m35zams. These are TESTS: no star start, no change of a production deck.

## The binary
**B = e6094f499**, branch `test-star-next-flux`, PROBLEM=star_vet, CUDA 12.9 + g++ 13: vet-star-next 6606c7253 + `face_surface` and `face_donor_both` with the faster code and 2:1 layers (abb06512f) + the smooth sideways share ffcfcff5b. No environment switch is left in it: SWEEPS1, NOLINE1, VET_SEG_RAMP and STEADYRAYS do nothing. It has one sweep with stage 1's line and the jump, as fsd1. face_one_state is not in it.

**New in B, in no star so far:** with the new flux on, the smooth share also enters the donor form at the theta and phi faces. So B with the keys is fsd1's flux in r, but NOT exactly fsd1's sideways. That is what the t9l62 arm is for.

First the usual gate (tiny_bsg_rel6_T; if it isn't 3.722e-11, send the number and wait), then print the md5.

    FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"

## Runs, 4 H200 each, in this order
| arm | start | keys | cycles | estimate |
|---|---|---|---|---|
| **t9B** | t9fin6's rst 15, as fsd1 | fsd1's command + binary B | 300 | 25 - 35 min |
| **b0** | bsg3d.00009.rst, cycle 29657 | X | 300 | 5 - 10 min |
| **b1** | the same | X, FS | 300 | 5 - 10 min |
| **z0** | m35zams, fresh | Z | 60 | a few min |
| **z1** | the same | Z, FS | 60 | a few min |

**No new reference for t9l62:** fsd1 and now1 to cycle 300 are there (c132, c133). bsg and m35zams need their control, as no run of theirs has this base.

**Control for t9l62, 2 cycles, only if it costs no waiting:** abb06512f (= B without the smooth share) with fsd1's command against fsd1's first two vet_e. We expect them equal bit for bit; if not, how many cells and by how much, and go on.

**bsg:** `-r G/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst -i bsg_evolved.athinput` (bsg_evolved_1210), nlim = 29657 + 300. X = nothing more: the deck names the scheme's keys. First 3 cycles of each arm with its step 2 and its conditions, as B is another binary. If the run stops at a key, send the line; don't work around it. Please also give b0 and b1 beside those of 05c3172b0 (no limit: two bases, and B has the smooth share).

**NOT TESTED IN ANY STAR: the new flux on the 2:1:2 layers** that the final bsg has. This file has none, and no evolved layered one is at Caltech. The layers are covered only by our small pieces (4 cycles of a fresh bsg piece, rules 2 and 3 of our gate).

**m35zams:** deck, sed line and command of req_sse (the run of c96), with `rad_vet/face_average=depth` (its arm 2) = Z.

**Output.** t9B as fsd1: vet_e in double every cycle, hydro_w and vet at 120 and 300. b0, b1: the same, from the deck. z0, z1: as in c96. verbose = 2 everywhere. No restart files except t9B's and b1's at the end.

**Check each log:** PAR_DUMP of t9B, b1 and z1 must show both keys true, b0 and z0 must not have them. A run with FS that gives the same vet_e as its control after 5 cycles is wrong (t9l62 and bsg): stop and tell us. In m35zams they may be nearly equal.

## Reading
    python3 coolcount.py TABLE VETT_DIR RUNS/t9fin6 now1=.. fsd1=.. t9B=..          (one_state_1210)
    python3 coolcount.py TABLE_z0.008 VETT_DIR FIRST_DIR b0=RUNS/b0 b1=RUNS/b1       
    stab.py, med.py, work.py of req_sse for z0, z1

FIRST_DIR for bsg: the production run's hydro_w and vet of cycle 29657, alone in a folder. The seam patch line is for t9l62 only. L_top, L_mid from user.hst.

## RULES, fixed before the runs. Opaque = chi dr >= 10 AT the cycle itself. Windows 285-292 | 293-300
**t9B against fsd1 and now1**
- (a) opaque cells below all six neighbours by > 5 % at 120 and at 300: at most 3 each; by > 2x: 0; (175, 32, 149) never.
- (b) flips at shells < 160: at most 13 in each window, largest abs(s) <= .2.
- (c) flips at shells >= 160: at most 7 in each window; largest step in the seam patch <= .05 in every window of 8 cycles from 1 to 300. fsd1 missed this with .064.
- (d) L_top, L_mid within 1 % of fsd1's and now1's at 300; 0 CLEAN WARNING, 0 DT_RETRY.
- (e) **NOT WORSE THAN fsd1:** largest step in the seam patch and at the second spot (k 8-52, j 34-78, shells 380-460), over all windows, each at most 1.2x fsd1's.

(a), (b), (d), (e) met: the form of B may take fsd1's place in the star version. (c) is the known seam flip, which today's flux has too at the second spot: a miss there is reported as a miss but is no reason against B if (e) holds. Any other miss: B's sideways form isn't used for t9l62 before we know why.

**b1 against b0**
- (a) opaque cells below all six by > 5 % at 120 and at 300: at most b0's + 3; by > 2x: at most b0's.
- (b) flips, all shells: at most the larger of 7 and b0's, each window; largest abs(s) at most the larger of .05 and 1.2x b0's.
- (c) largest step of any period in windows 285 - 300, shells < 160 and >= 160: each at most the larger of .05 and 1.2x b0's.
- (d) mean L_top and L_mid over cycles 200 - 300 within 1 % of b0's; median dt within 1 %.
- (e) CLEAN WARNING, DT_RETRY, stage fallbacks: not above b0's. Books: largest |res_E| and the change of the L_z ledger (CLEAN LZB) over the run at most 2x b0's or at round-off.
- VALID only if b0 has at least 100 opaque | thin faces at cycle 0 (chi dr >= 3 beside <= .1; c139: 549 in r, 13 in theta, 7 in phi). Otherwise nothing is said about the new flux.

**z1 against z0** (LZGATE's rule, as in c96)
- median AND worst a over the printed cycles from 12 on: at most 2x; linear iterations per cycle at most 1.1x; L_top at cycle 60 within 1 %; 0 CLEAN WARNING, 0 DT_RETRY.
- On record, no limit: z0 beside c96's two arms (median 7.9e-7 old flux, 2.25e-6 smooth share). The smooth share's 2.85x, limit 2x, stays a miss whatever z0 gives.

A miss stays a miss. Reported, no limit: s/cycle of every arm, cycles 64 - 119 (bsg, t9l62), without and with the keys, node named (fsd1: 7.04 with the old kernels; today's flux 5.01, both with a dump per cycle); iterations per cycle; shell mean E and push / g, largest change and where; the device peak.

Cost, measured on one A100 before this merge: 1.08x (goal 1.05x, missed).

## Test suite, CPU, beside the star runs (hpc-sm-02-09, 16 cores)
Two builds each of **e6094f499** and **3e4455435** (branch `pf-sn-off` = 6606c7253 + the smooth share alone): PROBLEM=built_in_pgens and PROBLEM=star_vet, OpenMP + MPI, `-ffp-contract=off`, Athena_M1_VGD_NMAX=4096. Per sha, from ITS tree:

    cd tests/vet_clean; python3 run_tests.py --exe BI --star-exe SV --jobs 4 --threads 4 --mpirun 'mpirun --oversubscribe --bind-to none' --keep --workdir W_SHA > suite_SHA.txt 2>&1
    (cd W_SHA; find . -name '*.rst' -delete; find . -name '*.bin' -o -name '*.hst' | sort | xargs md5sum) > SHA.md5

Estimate about 3 h per sha (66 min on 44 cores here). Don't put it on cores that a star run uses: a crowded core looks like a hang in the MPI tests.

**PASSED if** every test of e6094f499 passes, and every file of 3e4455435 is there in e6094f499 with the same md5. Files only in e6094f499: the new test face_surface and key_fatal's arms surf_split, surf_cs, donor_alone. Please send both txt files and the list of files that differ.

Please keep the start restarts and the last dumps of t9B, b0 and b1 until we answer.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

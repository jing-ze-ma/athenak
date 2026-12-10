# t9l62: does the false cooling at opaque | thin edges end? TWO runs of 40 cycles, one binary

**TESTS OF THE CAUSE, NOT A LANDING.** Arm 1's flux missed its own rule in our small cases (K4, below). Whatever these runs show, nothing goes into the production code from here.

**Why:** from t9fin6's rst 15, opaque cells beside thin gas cool until their E is below that of all six neighbours, with 1 and with 2 sweeps (c112-c115); cell (k, j, i) = (175, 32, 149), counted from 0, falls from 46,100 to 46 in 20 cycles. Your budget (c121) says which term takes the heat: the streaming part h+ of the outer r face, 7.7x the loss. By the letter of our rule it is the cause only in cycles 19-20, because until then the neighbour above is darker. Our model of the corner shows the same face and term. Two changes act on it:
- **The flux** (arm 1): `rad_vet/face_surface=true`: at an opaque | thin face the light starts from the opaque cell's surface, not from its centre. `rad_vet/face_donor_both=true`: the rays' flux at a face no longer jumps where the net flux changes sign.
- **The rays** (arm 2): environment variable `VET_SEG_RAMP=1`: the source along a ray is a ramp across a face, not a jump. With the jump, the rays are too bright at such edges in our corner.

**Binary:** study-facesurf-sw 74367cd33 = ed921d213 (the binary of sw1 and sw2) + four commits (`facesurf_ramp_74367cd33.patch`), PROBLEM=star_vet. STUDY ONLY.

**Runs,** 4 H200 each, restart, deck, keys and node count exactly as sw2 (your run2.sh), `SWEEPS1=2`, nlim = 32253 + 40 in one run:
1. `fsd2`: rad_vet/face_surface=true rad_vet/face_donor_both=true, VET_SEG_RAMP not set.
2. `rfsd2`: the same two keys AND VET_SEG_RAMP=1. It differs from arm 1 only by the ramp.

Environment variables must reach ALL ranks. SWEEPS1 shows in the log (`STUDY SWEEPS1 = 2`), **VET_SEG_RAMP does not**: write it into your status file, as you do for SWEEPS1. "Not set" means unset: an empty value counts as set.
Output of each: `vet_e` in double precision every cycle, as in sw2 (20 GB); `hydro_w`, `vet` and a restart file after the last cycle.

**Control before them, 2 cycles, only if it costs no waiting:** 74367cd33 without the two keys and without VET_SEG_RAMP, SWEEPS1=2: `vet_e` equal bit for bit to sw2's first two dumps. If not, tell us how many cells differ and by how much, and go on.

**Reading** (CPU, not on a login node; memory as for flipcount.py), `final_1209/lat_chi.py` beside the script:

    python3 coolcount.py TABLE VETT_DIR RUNS/t9fin6 sw2=RUNS/sw2,RUNS/sw2c bud1=RUNS/bud1 fsd2=RUNS/fsd2 rfsd2=RUNS/rfsd2

The first run named is the reference. If dumps of sw2 or sw2c are gone, put bud1 first and say so. The script needs every cycle from 1 to a run's end. Please send the output and the `cool_*.txt` files, and L_top and L_mid as in c118 (SCTIME_1210/L.out) for all four runs at the same cycles. Send arm 1's reading without waiting for arm 2.

**RULE, fixed before the runs,** the same for both arms. Opaque = chi dr >= 10 at cycle 0, one fixed list for all runs. Reference: sw2.
- **VALID** only if sw2 has >= 10 opaque cells below all six neighbours at cycle 40. With fewer, only the named cell is read.
- **(a) THE FALSE COOLING ENDS, the main judge:** at cycle 40 at most 10 % of sw2's count, AND (175, 32, 149) below all six in none of cycles 25-40, AND its E at cycle 40 at least half of that at cycle 0. More than 50 % of sw2's count: it does not end. Between: partly. The gas can have a few true minima of its own, so 0 is not asked for.
- **(b) FLIPS,** shells < 160, |s| > .05 as in 09gs, counted beside it. Scale, cycles 25-32 | 33-40: 1 sweep 32 | 21, 2 sweeps 10 | 13. Today's flips partly die down by themselves with 1 sweep, so a low count alone proves nothing. Better: at most 5 | 6. Worse: more than 10 | 13, or the largest |s| above 1.26 | 1.15.
- **(c) THIN GAS AND WALL ROWS:** flips at shells >= 160 at most sw2's + 5 (sw2: 2 | 1); E of the first and last theta row over the middle, cycle 40: not above sw2's x 1.1.
- **(d) LIGHT:** L_top and L_mid within 1 % of sw2's at cycle 40. A larger change is reported, not called wrong: nobody knows the true value here.
- **(e) COST:** s/cycle over cycles 5-23 at most 1.05x sw2's 6.069.
- **(f)** 0 CLEAN WARNING, 0 DT_RETRY.

A miss of any point but (a) is reported as that.

**What we know of arm 1, all on the CPU**
- **20 small 2-D cases,** fixed directions, 1,200 cycles, limit 1e-3 per cycle in the last 600: **19 pass, K4 MISSES.** K4 has a cell 8 deep on a cliff 1,230 deep. With this code it flips by up to a factor of about 10 until cycle 620 and then rests; with an earlier form of the second sweep it still flips by 7 % at cycle 1,200. Today's flux with 2 sweeps: 5 miss.
- **Errors in these cases** against a ray solution, today with 2 sweeps | arm 1: rms ln E .29-3.7 | .03-.15; force over all directions .13-.40 | .03-.16 (corrected for a fault of the test deck that takes 14.6 % off every force). CORRECTED 12-10 02:12 PST, with a better reference: vertical force, today | arm 1: E10 .228 | .165, E30 .250 | .275 (slightly worse). The other force numbers here are from the old reference.
- **The corner of t9l62** cut out of your dump, on the star's wedge, no gas motion, 48 cycles, 224 opaque cells. Falsely cooled, ever | at the end: today with 2 sweeps 12 | 9, arm 1 0 | 0.
- **Against the truth:** a Monte Carlo of the corner with the opacities of arm 1's settled state held gives a flux of 382; the code without the ramp has about 9 % less, and its E is 18-29 % too low in cells .03-3 deep, within 6 % elsewhere. "No false cooling" does not mean "the right E". Arm 2's settled state has not been compared yet.
- **Not mended by arm 1:** the rays are too bright at these edges. In the corner they carry 1.9x the energy supplied, more than with today's flux (1.4x), and E in the thin gas stays far below the rays' J.

**What we know of arm 2, CPU,** same cases and corner, this very binary:
- **20 of 20 cases pass,** the first form that does; K4 rests after cycle 6. rms ln E .015-.13, force over all directions .02-.16. CORRECTED 12-10 02:12 PST: the vertical force is better than today's in E3, E10 and E30 (.185 .228 .250 | .050 .135 .216).
- **Corner:** falsely cooled 0 | 0. Its end state differs from arm 1's by up to 36 % in E of single cells; which one is right is not known.
- The ramp with today's flux still cools 4 | 3 cells falsely (ADVFACE). So it is not an arm here.

**Checked on a 512 x 16 x 16 piece of t9l62,** CPU, 4 cycles, then 24 from the restart, SWEEPS1=2: 
- All switches off: bitwise to ed921d213 (29 files); for c53ccf979, the same code without the ramp switch, also the suite's 92 tests (3,037 dumps, 751 histories, 48 restart files).
- Both arms: 1 and 4 ranks bitwise; restart after 12 of 24 cycles: all arrays equal. 0 CLEAN WARNING.
- **The smooth star changes too:** E of the shell at tau 2.7 rises by 4 % in both arms (shell 197, cell depth 2.3); L above it by less than 3e-4. Nobody has checked which E is right there.
- Time on the CPU, loaded node: both arms +12 % per cycle against today's flux with 2 sweeps. So (e) may well miss.

**Not checked:** any GPU, the CUDA build too; an evolved restart; the star's full size. Both keys stop the run on the cubed sphere, with SMR and with layers.

Please keep both restart files and the last `vet_e`, `hydro_w` and `vet` until we answer.

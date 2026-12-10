# What the noise left in the landing pair does to the star: 4 short runs, E kept every cycle until read

**Why:** no dumps of the new form are left (Orion deleted its own, yours of 09gd are deleted), and the reading needs the same flux at 1e-7 and at 1e-9.

**Binary:** your study-smooth-e f10455807, md5 8dd72a73. **Deck and keys:** exactly 09gd's two arms, 60 cycles, 4 GPUs, each at two tolerances:
1. pair_7: `rad_vet/face_average=depth rad_vet/newton_conv_max=1e-7`
2. pair_9: the same with `newton_conv_max=1e-9`
3. old_7: `rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/newton_conv_max=1e-7`
4. old_9: the same with `newton_conv_max=1e-9`

If only one pair fits, take 1 and 2. All on the same GPU type. Keep bin/ (about 3 GB a run: vet_e every cycle; hydro_w, vet_vet and vet_face at the start and the end) until the reading is done.

**Reading** (CPU, python with numpy, 16 cores, 60 GB, a few minutes; not on a login node). The scripts look in RUNDIR/bin:

    python3 push.py  pair RUNS/pair_7 RUNS/pair_9;  python3 push2.py pair RUNS/pair_7 RUNS/pair_9
    python3 push.py  old  RUNS/old_7  RUNS/old_9;   python3 push2.py old  RUNS/old_7  RUNS/old_9

Control: both must print `start dumps equal True`.

**RULE, before the runs, for the pair, in each of the four ranges of tau (.01-.1, .1-1, 1-10, 10-30):**
- force: largest false lateral force in ANY cycle < 1e-3 g, the larger of central and one-sided differences (push2.py, `JUDGED`);
- averages out: slope of the summed velocity over cycles 20-61 (push.py, the `(20-)` slope) <= .5. A pure random walk has .5, so a narrow miss is a miss by this rule but does not prove a steady push; push2.py's `rms v over a random walk of the same kicks` is shown beside it, not judged.

The slope over cycles 5-20 is the start transient: shown, not judged. The old flux is shown beside it and not judged.

The force is -grad E/(3 rho), an ESTIMATE; push.py compares it with the dumped lateral flux in the last cycle and marks ranges that differ by more than 30 %. The edge rows in theta and phi are left out.

**For orientation, today's flux with the new stop** (Raven, one pair): largest, judged that way, 2.0e-3 | 9.1e-4 | 1.7e-4 | 1.2e-6 g, so missed at tau .01-.1; slopes .13 | .76 | -.14 | .16, so missed at tau .1-1 too.

Please send the full output of the four commands.

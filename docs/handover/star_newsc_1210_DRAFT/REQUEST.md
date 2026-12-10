# DRAFT, DO NOT SEND. Evolved t9l62 with the new SC: 1 sweep | 2 sweeps | 2 + face_surface | 2 + face_surface + wall gradient, 88 cycles each

**Open before sending:** (1) the form of face_surface (it missed WAVELIN's 20 cases, 17 of 20); (2) ranks and restart on the t9l62 wedge with the final sha; (3) c120's flip counts at cycles 100-120, which may answer a part.

**Why:** the final stars are to use the new SC (`ray_foot = overlap`), so each fix must be shown with it. Two questions about the evolved star: do the flips end with 2 ray sweeps in stage 1, and do the ~6000 opaque cells whose E changes by > 10 % in ONE cycle with the new foot (c102) settle, or keep moving?

**Binary:** study-starsc fb65dcdd3 (may change), STUDY ONLY = study-scprod 7022ad369 (the new SC as a key) + closure_sweeps 8be69b58f + face_surface (4d9a04b4e) + the wall gradient 08c3bb1ae. Needs no SWEEPS1: the key `rad_vet/closure_sweeps` takes its place, with the same answer as 09gs's ed921d213 (CPU: a small piece of t9l62 agrees to 1.4e-7 with a tight solver).
- Checked on the CPU: everything off = 7022ad369 bitwise, 557 files; new SC + 2 sweeps + face_surface, with and without the wall gradient: light 1e-14, no negative intensity, 1 | 4 ranks and restart bitwise on a small shell. The CUDA build compiles without face_surface (b48729ecd); with it not built; no GPU run.

**Runs** on 4 H200, all from 09gs's restart (cycle 32253) with its deck and keys:

| run | ray_foot | closure_sweeps | face_surface | VET_WALL_NOJUMP | cycles |
|---|---|---|---|---|---|
| `c1` | corners | 1 | false | unset | 88 |
| `o1` | overlap | 1 | false | unset | 88 |
| `o2` | overlap | 2 | false | unset | 88 |
| `o2f` | overlap | 2 | true | unset | 88 |
| `o2fe2`, `o2fe3`, from o2f's last restart | overlap | 2 and 3 | true | unset | 1 |
| `o2fw` | overlap | 2 | true | 2 | 88 |

Please name all three keys in every run, on the restarts too. `c1` is today's star and gives the scale. Please send the reading of c1, o1 and o2 before o2fw ends.

Output: `vet_e` in double precision after cycle 1 and after every cycle from 64 to 88 (0.5 GB each, 13 GB per run); `hydro_w`, `vet`, `vet_vet`, `vet_face` after the last cycle; a restart file only at the end of o2f; `verbose = 2`, ndiag = 1.

**Why 88 cycles:** 64 to settle, 24 judged. This was 16 + 24 in an earlier draft; changed before any of these runs, because of c118: from this restart the trunk foot's iterations fall until about cycle 50 and then stay, and the new SC's L_mid comes within .02 % of the trunk's only at about cycle 60. The new SC's own iterations were still NOT SETTLED by 09gz's rule at cycle 119 (+3.9 %), so 64 cycles settle the light, perhaps not everything. Each window is therefore read by itself. In our small cliffs a run can rest for about 18 cycles and then jump again, so all 24 cycles count.

**Reading** (CPU, not on a login node):

    export VETT_DIR=.../tests/vet_clean CYCLE0=32253 SETTLE=64 FOOT=RUNS/c1,RUNS/o1
    python3 movecount.py cells 88 RUNS/c1 RUNS/o1 RUNS/o2 RUNS/o2f RUNS/o2fw
    python3 ../stage1_sweeps_1210/endcheck.py $VETT_DIR cells_c1.txt cells_o2f.txt RUNS/o2fe2 RUNS/o2fe3
    python3 ../wall_nojump_1210/wallrun.py TABLE T0 RUNS/o2f RUNS/o2fw $VETT_DIR

x_n = ln E_n/E_(n-1) less its shell median. In a window of 8 cycles a cell FLIPS if |mean of (-1)^n x_n| > .05 (c81's count, with the shell median taken per cycle), and it MOVES if a single |x_n| > .05. Every run has three windows: 65-72, 73-80, 81-88. FOOT CELLS: E of o1 differs from c1 by > 10 % after cycle 1.

**RULES, fixed before the runs.** R = the mean over the three windows of c1's flipping cells at shells < 160.

VALID if R >= 64, and there are >= 1000 foot cells.

**Where R >= 64 comes from:** it must be possible to tell 10 % from 50 %. If each of R cells keeps flipping by chance with probability .1, the share found scatters by sqrt(.1 x .9/R), with .5 by sqrt(.25/R). Cells next to each other flip together (8 of sw1's sit in one corner), so we count one independent case per 4 cells, a guess. Then the two shares lie 2 + 2 scatters apart for R/4 >= (2 x .3 + 2 x .5)^2/.4^2 = 16, so R >= 64. For the record: 09gs asked for >= 100 and was missed by 4 (96); its verdict NOT VALID stays. This limit was set after 96 was known, but before any run of this request.

1. **THE FLIPS END** in an arm if it has, at shells < 160, at most 10 % of R flipping in EACH window; at shells >= 160 not more than c1 in the same window + 10 % of R; no more CLEAN WARNING and DT_RETRY lines than c1. NOT: more than 50 % of R in any window. Else: partly. Read for o1, o2, o2f and o2fw. For o2f the end check must also say SAME SOLUTION (d < .05 in at least 90 % of the cells); if not, its flips have not ended.
2. **THE CORNER at shell 149** (k 171-178, j 28-35, i 143-155) is cured in o2f if none of its cells flips or moves in cycles 65-88. In our model of it (the star's own wedge, no motion, 48 cycles) today's flux cools 12-17 of 224 opaque cells falsely with either foot and with 1 or 2 sweeps, face_surface none. So we expect o1 and o2 to miss this and o2f to meet it.
3. **The foot cells go QUIET** in an arm if at most 10 % of them move in cycles 65-88. They STAY restless if more than 50 % do. Else: partly.
4. **The wall gradient works with the rest:** 09gu's rule with off = o2f and grad = o2fw, and o2fw gets the same verdict as o2f in rule 1 (its end check left out).

"Quiet" does not say "right": which foot is closer to the truth at the cliffs is being checked here on small cases.

**Shown, not judged:** s/cycle over cycles 30-63 (no files there), passes and iterations per stage, device peak; moving cells at shells < 160 per window; median and 16-84 % of E(o1)/E(c1), E(o2)/E(o1) and E(o2f)/E(o2) at the foot cells at cycle 88.

Please send the script outputs and the `cells_*.txt`. Keep o2f's restart file and all `vet_e` until we answer.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

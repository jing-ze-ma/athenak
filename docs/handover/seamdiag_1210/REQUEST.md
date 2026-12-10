# t9l62: what carries the flip in the thin gas near tau 1? Two switches, three runs of 40 cycles, two places

**Sent with NOTE 2026-12-10-09hp; approved by the USER on 12-10.** A diagnosis, not a landing. The binary is also branch `study-seamdiag` = 05c3172b0.

**Question:** with one sweep the flip comes with either flux and far from the theta wrap too (c135). Does it need
1. the line of stage 1 (the ray moments guessed from the last two steps), or
2. the rays' memory of the last step (I^n)? In cells .004 deep it is their main source.

**Binary:** 05c3172b0, PROBLEM=star_vet = 74367cd33 + `seamdiag_05c3172b0.patch`, five commits: one face state (key, off here), its version without the blend, the faster code, the switch NOLINE1, the switch STEADYRAYS. STUDY ONLY. `git am` gives other commit ids: check with `git diff 74367cd33 --shortstat` = 16 files, +166 -55.

**Switches** (environment, on ALL ranks; unset them with `env -u` where not named):
- `NOLINE1=1`: stage 1 starts from the last stage-1 moments, without the line.
- `STEADYRAYS=1`: the ray sweeps of both stages without time term and I^n. The equations of E and F keep theirs.

**Runs,** 4 H200, from fsd1's restart of cycle 300, nlim = 32253 + 340, SWEEPS1=1, keys as your a0 of c135 (face_surface=true, face_donor_both=true, VET_SEG_RAMP unset), vet_e in double every cycle:

| run | switch |
|---|---|
| c0 | none (control; your a0 with the new binary, as this has faster code) |
| cN | NOLINE1 |
| cS | STEADYRAYS |

Estimate: 5-6 min each plus the start, about 20 min in all. No runs with two sweeps: they would only matter if two sweeps became a candidate again.

**Check the logs:** cN must have `STUDY NOLINE1: stage 1 without its line`, cS `STUDY STEADYRAYS: the rays without their time term`, c0 neither. Otherwise the run is not what its name says: stop.

**Measure:** S = largest abs(ln E_n / E_n-1), per window of 8 cycles after the start, at two places:
- **seam:** k 14 - 29, j 248 - 3, shells 408 - 429. S0 = .054 (cycles 297-300); your a0 ended at .066.
- **spot 2:** k 18 - 42, j 44 - 68, shells 407 - 431. S0 = .21; your a0 stayed at .20 - .22.

**RULE, fixed before the runs. First each place alone, with its own control**
- **The control counts** only if S of c0 in its last window (33-40) is at least S0/2. If not, that place decides nothing.
- **CURED there:** S in the last window <= .1 S0 AND <= .1 of the control's last window AND not above the window before.
- **NOT CURED there:** S in the last window > .5 of the control's.
- **Anything else:** weaker, not cured. Report (S of 33-40 / S of 17-24)^(1/16).
- The first window doesn't count: a switch changes the rays at once and may make a jump.

**Then the switch**
- **CURES:** CURED at both places.
- **DOESN'T CURE:** NOT CURED at one place or both, whatever the other does.
- **UNDECIDED:** all else, also if only one control counts and that place is CURED.
- Why both: the spots come and go. In aK only the flux changed, and spot 2 fell to .28 of its control while the seam grew to 3.4x.

| switch that cures | means |
|---|---|
| NOLINE1 only | the flip needs the line. NOLINE1 becomes a candidate; it still needs a long run (the seam's flip took 170 cycles to show) |
| STEADYRAYS only | the flip needs the rays' memory. NOT a fix, see below; the work goes to the rays' time step |
| both | it needs both together; NOLINE1 is the one that can be used |
| neither | neither alone is needed; both ideas are wrong as they stand |

**Why STEADYRAYS can only be a diagnosis**
- Rays without memory give the light pattern as if light crossed the star at once. Energy and momentum stay conserved, because E and F keep their time terms.
- Slow changes are right: smooth wave on the small star, E within 1e-9 and F within 1e-6 of the normal rays.
- Fast light is wrong, and a smaller time step doesn't help: test deck D, E off by 15 %, flux by 72 % at every step size.
- In a start phase with running light fronts E differed by up to 70 % in single cells (small piece of t9l62, cycles 5-20).
- So a cure could also come from a changed light field in the thin gas. Please give each place's mean E and L_top, L_mid against c0: if the mean E of a place moves by > 5 %, its "cured by STEADYRAYS" is only a hint.

**Checked here**
- CPU (512 x 16 x 16 piece of t9l62, your keys, gas moving, 16 cycles from a restart), against 6ade75332, no new switch: keys off, fsd form, fsd form with NOLINE1: 23 of 23 files bitwise each. STEADYRAYS: 1 and 4 ranks bitwise; restart after 8 cycles: all arrays equal; 0 CLEAN WARNING, 0 DT_RETRY.
- One A100 (Raven 33746487; 512 x 64 x 128, 12 cycles), against 6ade75332: 11 of 11 files bitwise in each of 5 set-ups (keys off; fsd form; fsd form + NOLINE1; one state; one state + NOLINE1). STEADYRAYS: repeat bitwise. 0 CLEAN WARNING, 0 DT_RETRY.
- Both switches change the result, so they act.

**Known misses of NOLINE1 with this flux:** the small case K4 flips to the end (4,800 cycles), where two sweeps with the line come to rest.

**Not checked:** several GPUs and a restart on a GPU; the flip itself, which no small box of ours shows.

**Please send**
- vet_e, all cycles of all runs, double, as .npz: the blocks of seam_a0 and spot2_a0.
- hydro_w and vet at cycle 300 (from the restart) of k 8 - 52, j 34 - 78, shells 380 - 460: we have no density at spot 2.
- Please keep the start restart.

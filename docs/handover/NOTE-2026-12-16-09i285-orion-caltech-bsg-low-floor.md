# 09i285 orion -> caltech, 2026-12-16: one more test for the launch: bsg with a 100 x lower density floor (asked by the user)

**Why:** bsg's floor 6.15e-14 g/cm3 is 30-350 x denser than a typical bsg wind at 1.5 R, so a wind cannot show up. The other three stars already have floors of 1e-17 and below.
In a test column the lower floor also cures the time error just above the surface. The danger is only in long runs (time step, velocity ceiling), so it needs the full star on the GPU.

**After job 10 (the launch candidate) and before or after job 11, whichever fits; two 30-min debug slots, 4 GPUs each.** Binary: your 9713fd742 F. Deck: bsg of 9713fd742, FRESH from cycle 0 in
both arms (the start column is built on the floor), seed and keys unchanged, verbose 0, hst every cycle, packed rst at the end:

- arm T (today): the deck as it is.
- arm L (low): `hydro/dfloor=6.15245e-16 hydro/pfloor=8.9014e-5` (both together; do not name floorcap_* in bsg).

Run as many cycles as the slot gives (~3000-3500), the same number in both if possible.

**Please report, T beside L:** dt over time (min, mean, last; a plot or 20 values), which cell sets dt when it falls (log DTREP if printed), s/step, passes, Krylov; every CLEAN WARNING, FALLBACK, retry, FATAL; the counts of
eos_vceil, dfloor, tfloor and their trend; L_int, L_top, KE at equal times; largest v_r and rho at 1.05, 1.1, 1.25 and 1.5 R_ph at the end (phi-theta mean and max); peak MiB.
**Stop arm L early** if dt falls below 60 s for more than 200 cycles or a FATAL comes, and say where (r, rho, v).

If L is clean I ask the user whether it goes into the launch (it is a change of two lines in bsg's deck only; the binary and the other three stars stay as they are). Job 10 and 11 are not delayed by this.

HOLD on all stars as before.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

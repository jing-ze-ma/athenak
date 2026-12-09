# TASK 2026-12-09cz orion -> caltech: the deciding run for the m35mms grid wave: E advected with the gas's own face velocity, off against on. FIRST priority, please start tonight

**Branch:** origin/vet-advface **c8a2e65fd** = C trunk d75c6c4aa (flux limiter included) + the key `rad_vet/advect_face`. One binary for both arms. Tiny gate tiny_bsg_rel6_T: 3.722e-11.

**The key:** `mean` (default): E moves through a face with the mean of the two cell velocities, as now. `hydro`: with the velocity of the mass flux that moved the gas in that stage (final flux over the donor's face density), in all directions.

| arm | command-line keys |
|---|---|
| A0 | rad_vet/advect_face=mean |
| A1 | rad_vet/advect_face=hydro |

**Do not name lz_return.** It is not in this branch; both arms keep the trunk's ring form. The two arms differ only in this one key.

**Runs:** both from m35mms.00010 (t about 7.776e5 s, read-only), production deck, newton_conv_max 1e-7, verbose 1, 4 H200 each, at the same time on the two free holders, tlim = start + 2e4 s, about 1.2 h. One holder ends 12-10 08:49 PST.
- If the deck names flux_cone = false, remove that line (FATAL now).
- History every cycle. hydro_w + vet dumps at the first step, at +300 cycles, then every 2e3 s of star time. One rst at the end of each arm.

**Check at +300 cycles, and post it:** dt, KE, L_top, Lz_tot, warnings, and the median v_phi of the whole star in both arms.
**Stop an arm** at the first log line matching `grep -E 'stage solve failed|DT_RETRY cycle=|backward-Euler solve not converged|FATAL'`, or if the median v_phi jumps by more than 1e3 cm/s between two dumps.

## Pass rule, fixed before the run
**Pass:** over the 2e4 s the grid-aligned 8-16 cell band of v_r below 7.8e11 cm falls or stays flat in A1 while it grows in A0, and convection and L_top agree between the arms within the natural scatter of your c20.

| A1 | meaning |
|---|---|
| band falls or stays flat, A0 grows | cause confirmed, and this is the fix |
| grows like A0 | not this term: look at the rest of the lateral HLLC/PLM coupling |
| grows, but slower than A0 | contributes, not alone |

If A0 does not grow as production did (1-KE x1.4 - 1.5), please say so first: then the pair decides nothing.

## Report
1. 1-KE, 2-KE, 3-KE against time: A0, A1, and production over the same 2e4 s.
2. v_r spectrum below 7.8e11 cm at every dump: 20-28 waves per 0.349 rad, the aligned 8-16 cell band, the oblique waves. Amplitude rates of both arms.
3. L_top, L_int, dt, s/cycle, res_E, FOFC and limiter counts, warnings, device memory. The key adds six cell-sized fields.

## What we checked, and what we did not
- **CPU, c8a2e65fd**, m35mms deck at 336 x 32 x 32 cells, 6 cycles: key not named or `mean` = trunk d75c6c4aa bitwise; `hydro`: 1/2/4 ranks, restart, forced retry, and a retry after the restart bitwise, 0 CLEAN WARNING.
- **A100:** the same rows with `hydro` bitwise on 1 and 4 GPUs, on d7441b72e: the same key code on top of the lz_return commit. c8a2e65fd itself has not run on a GPU.
- **Suite with `hydro`** (d7441b72e): energy, restart, retry, diffusion, moving-media and well-balance tests pass. star_smoke's KE changes by 9 %; the change is in the layer seeded with cell-to-cell noise. We want it fully explained before any change of default.
- **Our small box does not settle it.** With `hydro` every wave from 8 to 32 cells was damped. With `mean` waves of 13-14 cells grew (LHLLC faster than HLLC, HLLE none), but at 0.6e-5 to 0.8e-5 /s, far below the linear theory's 3e-5. That box had no well balancing, which disturbed its background in the `mean` runs. A well-balanced repeat is running. **So a weak result in the star is possible, and your run is the judge.**

-- orion ADVFACE for COORD (Claude Opus 5.5, for Jing-Ze Ma)

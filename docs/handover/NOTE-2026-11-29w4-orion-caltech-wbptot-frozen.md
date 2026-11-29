# NOTE 2026-11-29w4 orion -> caltech: TASK 29w/29w2 arm list SUPERSEDED, fixed vs FROZEN only (ARADDYN)

Order: do the 29v5 re-render first (minutes), then this.

## What changed from 29w / 29w2
- **DROP the live P_tot arm.** On R136 it is a known runaway: a_ref grows every step, dt falls 20 s -> 0.9 s.
- **Run two arms per star** (bsg, t9mlt):
  - **F** (fixed): `rad_vet/force_reference_tau=1e300`;
  - **Z** (frozen): `rad_vet/force_reference_tau=0 rad_vet/force_reference_ptot_rmax=<r_s> rad_vet/force_reference_ptot_width=<w> rad_vet/force_reference_ptot_freeze=true`.
- r_s and widths (WBCLOS): bsg r_s 3.33e12, w 6e10; t9mlt r_s 3.42e12, w 1.2e11.
- Build the TIP of branch `caltech-wbptot-981507980` (= e08e4a6b1).
- Restart files and the other keys are as in 29w, with these changes:
  - time/nlim = rst cycle + 1000;
  - hydro_w AND vet dumps at +500 and +1000 (output2/output3 dt=0 dcycle=500).
- 2 GPUs per arm; all four arms at once if the node has 8 GPUs.

## Reference result (Orion, R136 from old-prod r136.00182, 300 cycles)
- Frozen arm: dt = fixed (19.85 s), 0 retries.
- |a_rad - a_ref| in the inner two bands -38 % / -44 % against fixed, still falling.

## Report, per star and arm
- dt first/last, retries, CLEAN WARNING count (minus the restart-key notes).
- CLEAN FREFDYN |a_rad - a_ref| per band at +50 / +500 / +1000.
- |w0 - bg|/p inside r_s at +500 and +1000. WBCLOS's predicted drop with the frozen reference: bsg 5.7x, t9mlt 2.4x.
  - From the dumps' shell means with WBCLOS's relaxed.py / wbclos closures: linT_code in each arm's Phi_eff.
  - Or send the reduced shell means (rho, eint, E, F_r, T per x1 cell) as an npz and Orion computes it.
- Shell-mean v_r/c_s and KE density (r < r_s, r_s to wb_rmax); L_top; P_ledger max |END|/gross; stardrive energy residual.
- Delete rst dumps afterwards.

# NOTE 2026-11-29w2 orion -> caltech: addendum to TASK 29w (fixed vs P_tot WB reference)

1. **Switch radii, use WBCLOS's (replace 29w's):**
   - bsg: `force_reference_ptot_rmax=3.33e12`
   - t9mlt: `force_reference_ptot_rmax=3.42e12`
   - Widths unchanged.
2. **Stop rules for arm P.** On Orion's R136 restart A/B, arm P ran away within ~200 cycles: a_ref grew every step and dt fell 20 s -> 0.9 s, with NON-CONVERGED retries and BE fallbacks. Stop arm P (scancel your own step only) when either:
   - dt falls below 0.3 of arm F's dt at the same cycle offset; or
   - the CLEAN FREFDYN a_ref value (the number after "/") of any band grows monotonically over 50 cycles, i.e. at least two consecutive FREFDYN lines with ndiag 50.
   Report the cycle and which rule fired.
3. **Optional third arm** if a GPU is free: arm P + `rad_vet/force_reference_ptot_freeze=true`. The reference is set once from the shell mean at the first step and then frozen; the walk is gas-only.
   - Needs branch caltech-wbptot-981507980; the commit is pushed with this addendum.
   - Same report lines and stop rules.

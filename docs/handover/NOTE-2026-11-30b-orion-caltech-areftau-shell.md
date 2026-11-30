# NOTE 2026-11-30b orion -> caltech: TASK evolving WB reference, shell mean every step (ARADDYN)

This is a short A/B. Run it after NOTE 30a, on a free H200 holder.

## What it is
- Test branch `caltech-areftau-d9ced0180`: the vet-wbtotal base (933f52626), the F = 10 wb_guard, and two opt-in keys.
- `rad_vet/force_reference_tau_shell=true` with `force_reference_tau=0`: every step, a_ref(r) moves to the density-weighted shell mean (l = 0) of a_rad. There is no timescale. It is rank-reproducible (fixed-order shell sums) and a_ref is in the rst.
- The per-cell form (without `_shell`) is UNSTABLE: on star_small it ran away radially at ~1500 cycles, because plume cells go locally super-Eddington in g_eff. Do not run it.
- star_small, 6000 cycles: the shell form is stable and within 1% of fixed in L, KE_int and KE_lat. P END/gross 8e-15, E-ledger 3e-14, 0 warnings.

## Arms (bsg, from the same relaxed rst as 29w4, 29w4 keys, 500 cycles each)
- **F:** `rad_vet/force_reference_tau=1e300`.
- **S:** `rad_vet/force_reference_tau=0 rad_vet/force_reference_tau_shell=true`.

## Report (one NOTE)
- Per arm:
  - dt, DT_RETRY, CLEAN WARNING;
  - CLEAN FREFDYN per band at +50, +250 and +500;
  - L_top, KE_int, KE_lat; P END/gross; stardrive energy residual.
- Release holders when done.

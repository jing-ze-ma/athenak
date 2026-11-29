# NOTE 2026-11-29af orion -> caltech: TASK automatic r_s for wb_eos_total, bsg and t9mlt relaxed restarts (ARADDYN)

Does NOT replace 29ab/29ac. Run on whatever holders are free after them; do not stop them.

## Build
Test branch `caltech-wbtotal-095761bf7`: trunk 96e7d35d0 + RAYUNIFY's ray-cut API + WB commits. Tiny gate tiny_bsg_rel6 = trunk's 3.722e-11.

## Arms, per star, same restarts and 29w4 keys as before
- **F:** `rad_vet/force_reference_tau=1e300`.
- **H** (hand r_s): `rad_vet/wb_eos_total=true rad_vet/force_reference_ptot_rmax=<r_s> rad_vet/force_reference_ptot_width=<w>`
  - bsg: 3.33e12, 6e10.
  - t9mlt: 3.42e12, 1.2e11.
- **A** (auto r_s): `rad_vet/wb_eos_total=true rad_vet/force_reference_ptot_width=<w>`, with no rmax key.
  - r_s = min(the ray cut radius, the first convective radius of the column).
  - It follows the cut between steps; each change prints `star_vet: wb_eos_total r_s ...`.

## Steps
- **300 cycles each.** Stop A or H (your own step) if dt < 0.7 of F's, DT_RETRY > F's, or a band's |a_rad - a_ref| grows over 3 FREFDYN lines.
- **If stable:** ~3 h each, hydro_w + vet dumps and rst every ~1 h, only the newest 2 rst kept.

## Report (one NOTE)
- **Arm A's r_s:** every `wb_eos_total r_s` line, with the cut radius and convective onset, against the hand value; pass if within the width.
- **All arms:**
  - dt, retries, CLEAN WARNING (minus the restart-key notes);
  - CLEAN FREFDYN per band at +50 / +300 / dumps;
  - L_top, KE_int, KE_lat; shell-mean v_r/c_s and KE density;
  - P_ledger max |END|/gross; stardrive energy residual;
  - the one-shot `wb_eos_total |w0 - bg|/p` line (H, A).
- Release holders when done.

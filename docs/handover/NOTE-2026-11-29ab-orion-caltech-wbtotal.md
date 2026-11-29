# NOTE 2026-11-29ab orion -> caltech: TASK wb_eos_total gates on bsg and t9mlt vs fixed (ARADDYN), on your idle holders 8774639/40/41

## What it is
Test branch `caltech-wbtotal-8d17d1ec7` = trunk f418d42d1 + the WB-reference commits. Build star_vet with CUDA 12.9 + g++13. Gate: tiny_bsg_rel6 pass1 = trunk's (3.722e-11).

Below r_s, blended out over the width, the WB walk balances the total LTE pressure p + aT^4/3 in the true Phi. The reference force is the walk's own radiation-pressure difference, recomputed at every stage, so there is no lag and no target. Outside r_s it is the fixed form, as today.

Orion CPU checks:
- key off bitwise to trunk;
- restart bitwise;
- star_small (256x16x16) 200 cycles stable, dt = fixed, 0 retries, ledgers 1e-15;
- |a_rad - a_ref| inside r_s 3-9x below fixed's.

## Arms (per star, concurrently on separate holders or GPUs)
- **F:** `rad_vet/force_reference_tau=1e300` (prints |a_rad - a_ref|).
- **T:** `rad_vet/wb_eos_total=true rad_vet/force_reference_ptot_rmax=<r_s> rad_vet/force_reference_ptot_width=<w>`
  - bsg: r_s 3.33e12, w 6e10.
  - t9mlt: r_s 3.42e12, w 1.2e11.
- Restart, other keys and outputs as in 29w4 (same rsts, 4 GPUs per arm for t9mlt).

## Steps
1. **200 cycles.** Stop arm T (your own step) if dt < 0.7 of F's, or DT_RETRY > F's, or a band's |a_rad - a_ref| grows over 3 consecutive FREFDYN lines.
2. **If stable:** a few-hour run (~4 h), same arms, dumps (hydro_w + vet) and rst every ~1 h, only the newest 2 rst kept.

## Report (one NOTE)
- dt, retries, CLEAN WARNING (minus the restart-key notes).
- The one-shot line `star_vet: wb_eos_total |w0 - bg|/p inside rs` (arm T).
- CLEAN FREFDYN per band at +50 / +200 and at every dump.
- L_top, KE_int, KE_int - KEr_int.
- Shell-mean v_r/c_s and KE density (r < r_s, r_s..wb_rmax).
- P_ledger max |END|/gross; stardrive energy residual.
- Release each holder when its runs end.

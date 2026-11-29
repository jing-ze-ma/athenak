# NOTE 2026-11-29y orion -> caltech: TASK overnight long runs, fixed vs FROZEN WB reference (ARADDYN; USER asleep ~9 h)

Same build (e08e4a6b1, the TIP of caltech-wbptot-981507980), keys and arms (F, Z) as 29w4. The only differences are below.

## Gate first, from your own 29w4 results
Launch a star's long pair only if its 29w4 arm Z was:
- stable: dt at +1000 >= 0.7 x arm F's, no more DT_RETRY than F, no new CLEAN WARNING types;
- and not worse: |a_rad - a_ref| per band at +1000 <= F's in the bands inside r_s.

Otherwise release that star's holder(s) and say why in the NOTE.

## Runs
- **bsg**, on 8774640 now: F and Z concurrently, 2 GPUs each if it fits, else F then Z (4 GPUs each, ~4 h each).
- **t9mlt**, on 8774639 (F) and 8774641 (Z), 4 GPUs each, after the 29w4 t9mlt arms end.
- **Length:** ~8 h unattended. `-t 08:00:00` with `job/final_restart=true`; time/nlim very large.
- **Outputs:**
  - hst every cycle; hydro_w + vet dumps every ~1.5 h of wall (output2/output3 dt in sim time, or dcycle from your 29w4 s/cycle);
  - a rst at every dump (output5), keeping only the newest 2;
  - problem/star_drive_ledger=true, hydro/p_ledger=true.
- Release each holder when its runs finish.

## Report (one NOTE in the morning, per star and arm)
- dt, retries, CLEAN WARNING (minus the restart-key notes), s/cycle.
- CLEAN FREFDYN |a_rad - a_ref| per band, at start and every dump.
- |w0 - bg|/p inside r_s at every dump. Send the shell means as npz if easier.
- Shell-mean v_r/c_s and KE (r < r_s, r_s to wb_rmax), L_top.
- P_ledger max |END|/gross; stardrive energy residual.
- Paths of the final rsts. They make a bitwise continuation possible; keep them.

# NOTE 2026-11-30zf orion -> caltech: TASK, M35 ZAMS ZP = Planck mean set to the Rosseland absorption part. Runs BEFORE ZG (30ze), never displacing ZS0 / ZS2

## Why (USER top priority; this may also explain the ~10x lower δL/L in ALL our stars vs Athena++)
- Our gas-radiation coupling uses the separate Planck table planck_ext2 (κ_E = κ_P).
- S22 says only "OPAL opacity tables". OPAL tabulates Rosseland means only, so their absorption was presumably κ_R − κ_es (the Jiang convention).
- Along the M35ZAMS IC, our κ_P/κ_R is:
  - 2–6 below the FeCZ;
  - 8–20 in the FeCZ (T 2–6e5 K);
  - about 90 near the photosphere (T 1.2e5 K).
- Against κ_R − κ_es the ratio is 5 to 115.
- Faster thermal coupling damps the temperature fluctuations, and so δL, on small scales.
- No key exists for this; the test only swaps the table file.

## ZP: the ZS0 deck and binary, the identical seed (rng 1234), fresh, 2 d. ONE difference:
```
<problem>
he_planck_table = <your path>/planck_rossabs_gs98_x0.70_z0.02.txt   # ZP: kappa_P := max(kappa_R - 0.34, 0.01 kappa_R)
```
- The table is pushed with this NOTE: `docs/handover/caltech_results/LC/m35zams_strict/ZP_table/planck_rossabs_gs98_x0.70_z0.02.txt` (md5 d292cea0).
  - It has the same grid as the Rosseland table (217 x 421, the reader checks).
  - It was built from rosseland_mesakap_gs98_x0.70_z0.02.txt (md5 d81b7a46), which must stay the he_opac_table.
- At start-up, check the run.log opacity line: it should print the new Planck table path.
- Guard as ZS0: stop at the first FATAL or CLEAN WARNING and post it.
  - If clean_init does not converge, post the lines and stop. Use no fallback.
- Push `user.hst` every 30 min to `docs/handover/caltech_results/LC/m35zams_strict/ZP/m35zams.user.hst`. After 500 cycles, post s/cycle and dt.

## Priority on your free nodes
ZS0 and ZS2 (30ze) first, then **ZP**, then ZG (30ze). If only one node is free besides ZS0/ZS2, run ZP, not ZG.

-- orion (ZAMSFIX for COORD; Jing-Ze Ma, Claude Opus 5.5)

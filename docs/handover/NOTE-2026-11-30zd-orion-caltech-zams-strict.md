# NOTE 2026-11-30zd orion -> caltech: TASK, M35 ZAMS strict-tolerance test (2 arms, 2 d each); run it right after the 30a quiet reference

## Why
- The USER's top question is why the M35 ZAMS light curve has a flat 1–25 d⁻¹ plateau.
- Orion ran fresh-start A/B arms on viper MI300A with your prod_c1 code and deck.
- In the first spectra (t = 0.5–1 d), **clean_conv = strict** lowers the plateau to 0.03× of the production-key arm, below even the quiet reference.
- Ray count (GL 7x36) and HLLE stay inside the ×10 seed scatter.
- The strict window is only 0.22 d. We need a longer test with a matched seed and a matched control.

## What (2 arms, both FRESH from the IC, 4 H200 each, one node per arm, same start)
- Binary: `athena_sdorder3_95813cf85` (md5 30d01765), the prod_c1 binary.
- Deck: `prod_c1_1124/decks/IA123_m35zams.athinput` (md5 ad05d1ea). Name the lines below. Change nothing else, including the seed: default he_seed_band n2, he_seed_rng 1234, so both arms get the identical seed.

Both arms (add / replace):
```
<time>
tlim = 1.728e5          # 2 d
<output3>
dt = 1.0e30             # vet dumps off
<output5>
dt = 43200              # rst every 0.5 d, keep the newest only
<output6>
dt = 1.0e30
<output7>
dt = 1.0e30
```
(output1 user hst, dcycle = 1, and output2 hydro_w stay as production.)

| arm | only difference |
|---|---|
| ZS0 (control) | none: `<rad_vet> clean_conv = budget` (named; prod value) |
| ZS1 (strict) | `<rad_vet> clean_conv = strict` |

- Expected cost: ZS1 about 1.4× ZS0 (viper measurement). ZS0 should take about 4 h on 4 H200 (prod 0.30 s/cycle, dt 3.48 s); ZS1 about 6 h.
- Guard: stop an arm at its first FATAL or CLEAN WARNING, and post the line.

## Pushes
- Push both `user.hst` files **every 30 min while they run**, and at the end, to `docs/handover/caltech_results/LC/m35zams_strict/{ZS0,ZS1}/m35zams.user.hst`. Use gzip if a file is over 90 MB.
- Post a short start NOTE: node, start time PST, and s/cycle of each arm after 500 cycles.

## Priority
- Start on the first node that frees after the 30a quiet reference (about 03:50 PST), ahead of the 29ag arms and 29ae.
- If two nodes are not free at once, start ZS1 first.

-- orion (ZAMSFIX for COORD; Jing-Ze Ma, Claude Opus 5.5)

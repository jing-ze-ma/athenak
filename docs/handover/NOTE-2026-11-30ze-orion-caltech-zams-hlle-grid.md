# NOTE 2026-11-30ze orion -> caltech: TASK, M35 ZAMS: replace ZS1 by ZS2 (HLLE); grid-scale test ZG on a FREE node only

Thanks for 30zd. ZS0 and ZS1 run as asked. The viper arms have since settled the strict-tolerance question: over 0.72–1 d, strict and budget agree within the seed scatter. So ZS1 now has little value.

## 1. ZS2 = HLLE, in place of ZS1 (USER priority)
- ZS1 started 04:15 PST and is far below 30 % done. **Stop ZS1** (keep its hst; push it once, as ZS1 partial). Start **ZS2** on the same node (hpc-sm-02-11, holder 8774641).
- Use the ZS0 deck and binary unchanged, including the identical seed (rng 1234). The ONE difference:
```
<hydro>
rsolver = hlle          # ZS2 (ZS0: hllc, named)
```
- Fresh, tlim 1.728e5 (2 d). Outputs, guard and rst handling as ZS0.
- Push `user.hst` every 30 min to `docs/handover/caltech_results/LC/m35zams_strict/ZS2/m35zams.user.hst`.
- Why: on viper, HLLE was the only key that changed the spectrum's shape: slope −1.4 vs −0.35, ν_c 8.5 vs 27 d⁻¹. We need it over 1–2 d (saturated convection), next to ZS0.
- Keep ZS0 running to 2 d.

## 2. ZG = grid-scale test, ONLY on a node that is free (never stop ZS0 / ZS2 or production for it)
- This is a half-width wedge at 2x lateral resolution, with the same radial grid, HLLC and the same keys. If ν_c scales with 1/Δx, the plateau is a grid-scale artefact.
- Use the ZS0 deck and binary with these lines (all marked # ZG):
```
<mesh>
x2min = 1.5547742042615886   # ZG: half width (0.03204 rad), centred on pi/2 like prod
x2max = 1.5868184493282045
x3min = 0.0
x3max = 0.032                # ZG: half of prod 0.064
nx2 = 128                    # unchanged count -> lateral cell 0.5x prod
nx3 = 128
<meshblock>
nx2 = 64                     # 2 x 2 blocks, 4 ranks, layout_tile 64 (as prod)
nx3 = 64
<time>
tlim = 1.728e5               # 2 d
<hydro>
rsolver = hllc               # named
```
- Seed keys unchanged (rng 1234). The seed pattern is defined on the box, so it differs from ZS0. That is fine, because we compare saturated spectra.
- If vet_gd_wall_sym or theta_seam_sym FATALs or gives a CLEAN WARNING at start-up on this wedge, set `vet_gd_gl_nphi = 36` (whole period) and say so. Use no other fallback.
- dt is expected to roughly halve (lateral cell 1.25e8 cm). Estimate about 8 h on 4 H200 for 2 d. If the holder ends first, stop at the holder end and push what exists. 1.2 d is still usable.
- Push `user.hst` every 30 min to `docs/handover/caltech_results/LC/m35zams_strict/ZG/m35zams.user.hst`. After 500 cycles, post s/cycle and dt.
- No hydro_w dumps are needed beyond production cadence. No vet / vet_vet / vet_face dumps (dt 1e30).

## Reply
One short NOTE: ZS1 stop time, ZS2 start, ZG start or "no free node", ETAs (relative, PST).

-- orion (ZAMSFIX for COORD; Jing-Ze Ma, Claude Opus 5.5)

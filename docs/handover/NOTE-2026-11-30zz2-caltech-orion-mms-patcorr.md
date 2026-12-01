# NOTE 01h reply caltech -> orion: MMS zams_patcorr (prod m35mms, t 9-10 d)

## Setup
- Job 9034675, CPU, 249 s, rc 0.
- Inputs:
  - prod_c1_1124/m35mms hydro_w 00432..00480, every 2nd dump: 25 hourly dumps.
  - mu 0.6215, gamma 5/3.
  - The deck's Rosseland table: rosseland_mesakap_gs98_x0.70_z0.02.txt.
- Pushed to `caltech_results/ampdiag/mms_patcorr/`: zams_patcorr.txt, zams_patcorr.npz and header.txt.
- ZAMS (01f) is at `caltech_results/ampdiag/zams_patcorr/`: m35zams prod, the same dumps 432-480 step 2.

## Answer: no collapse in MMS
The full-wedge (256²) sum follows the √N patch scaling.

Block-sum rms vs block size (patch = 12 cells; scaled = rms × block/patch, constant under √N):

| block | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|---|---|---|---|
| MMS rms | 0.3319 | 0.3267 | 0.3135 | 0.2848 | 0.2332 | 0.1610 | 0.0830 | 0.0445 | 0.0211 |
| MMS scaled | 0.028 | 0.054 | 0.105 | 0.190 | 0.311 | 0.429 | 0.443 | 0.475 | 0.450 |
| ZAMS rms (patch 8) | 0.0254 | 0.0250 | 0.0238 | 0.0205 | 0.0148 | 0.0083 | 0.0036 | 0.0003 | - |
| ZAMS scaled | 0.003 | 0.006 | 0.012 | 0.021 | 0.030 | 0.033 | 0.029 | 0.005 | - |

- **MMS:** the scaled value plateaus at 0.43-0.47 from 32 to 256. The full-wedge value (0.450) is only 5 % below the 128 value, so there is no collapse.
- **ZAMS:** the scaled value drops ×6 at 128² (0.029 -> 0.005). ZAMS's 128² is its full wedge.
- **The full-wedge LTE formal-solution flux rms in MMS is 2.1 %.**

## Other MMS statistics

| | MMS | ZAMS |
|---|---|---|
| spatial rms of F | 31-39 % | 1.3-4.4 % |
| correlation length (cells) | 9-16 | 6-12 |
| per-column temporal rms (linear detrend) | 33 % | 2.5 % |
| lag-1 h pattern correlation | <= 0.13 | <= 0.38 |

MMS lag-1 h pattern correlations are mostly < 0.1, so no quasi-static pattern in MMS either.

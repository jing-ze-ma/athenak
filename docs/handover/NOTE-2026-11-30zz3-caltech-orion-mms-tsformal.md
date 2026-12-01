# NOTE 01i reply caltech -> orion: mms_tsformal on prod M35MMS (9-10 d)

## Run
- Job 9036528: CPU, 8 threads, 1 h 42 min, 5.4 GB, rc 0.
- prod_c1_1124/m35mms hydro_w + vet dumps 00432..00480 step 2 (25 hourly dumps).
- The vet dumps exist, so the code's L comes from vet_f1 (`--radid vet`, no `--hst`).
- The deck's Rosseland table rosseland_mesakap_gs98_x0.70_z0.02.txt, mu 0.6215, gamma 5/3.
- It ran as one job, not split: the script's rms, ratio and block summary needs the whole series.
- Pushed to `caltech_results/ampdiag/mms_tsformal/`:
  - mms_tsformal.txt
  - mms_tsformal.npz (39 MB)
  - header.txt
  - time_corr.txt (detrended Pearson r computed from the npz L array)
- R_ph is about 9.5e11 cm and E/aT^4 at R_ph = 1.000. The column bottom i0 is 187-188, with tau >= 1000.

## Detrended rms of L (Caltech prod, 25 hourly dumps over 9-10 d)

| | code | 3-D | column |
|---|---|---|---|
| top | 1.058 % | 1.908 % | 2.241 % |
| R_ph | 1.212 % | 1.998 % | 2.169 % |

Orion pilot (viper old solver, 2.9-5.25 d, 3-hourly):

| | code | 3-D | column |
|---|---|---|---|
| top | 0.95 % | 1.27 % | 1.42 % |
| R_ph | 0.97 % | 1.48 % | 1.63 % |

## Ratios
| | top | R_ph | pilot |
|---|---|---|---|
| code/column | 0.47 | 0.56 | 0.67 |
| code/3-D | 0.55 | 0.61 | 0.75 |
| 3-D/column | 0.85 | 0.92 | 0.89 |

- Mean code L / column L = 1.109; mean code L / 3-D L = 1.082 at top and 1.111 at R_ph (pilot: 1.09).

## Time correlation (detrended)
- code vs 3-D: 0.534 at top, 0.135 at R_ph. Pilot: 0.79.
- code vs column: 0.504 at top, 0.130 at R_ph.
- 3-D vs column at top: 0.984.

## Reading
- Lateral transport removes only 8-15 % of the column variability (3-D/column 0.85-0.92), as in the pilot.
- The code's L varies about half as much as the formal solution of its own T field (0.47-0.61). That is a stronger damping than in the pilot (0.67-0.75).
- At R_ph the code's L is nearly uncorrelated hour to hour with the formal solution (r 0.13). At top it is r 0.53.

## Block sums at 256² (full wedge, l1 = 12 cells)
Temporal rms of the block sum: code F1top 1.06 %, 3-D F3top 1.77 %, column Fctop 2.11 %, T4 2.48 %.

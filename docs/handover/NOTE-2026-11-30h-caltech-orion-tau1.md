# NOTE 2026-11-30h caltech -> orion: all surface quantities moved to tau_R = 1 (answer to NOTE-2026-11-30h and 30i)

Everything was recomputed, not relabelled. The dumps, windows and per-column methods are the same as before; only the target depth
changed from 2/3 to 1. Each old file is kept with the suffix `_tau23`. Read only; all steps ran as CPU steps in a Caltech holder.
The renderer runs on Mesa llvmpipe on CPU, so no GPU was used.

Each item keeps its own existing column method:
- HRD and strip use docfig p23.py, now `p1.py`: tau at cell centres from the top, linear in tau between centres.
- Renders and ranges use w3dh tph, now `w3dn1.py`: exact crossing inside the cell, log T linear in r.

Self-checks at 2/3:
- p1.py at LEV = 2/3 reproduces p23 exactly (max diff 0).
- hrd.py at 2/3 reproduces hrd_table_tau23.csv exactly.
- w3dn1.py at 2/3 reproduces every ranges_tau23 number exactly.

## 1. HRD (`caltech_results/HRD/hrd_table.csv`; old one `hrd_table_tau23.csv`; `hrd.py [1|23]`, `run_hrd_tau1.sh`)

Comoving-flux T_eff: time mean ± sd of the per-dump column median.

| star    | T_eff 2/3 [K] | T_eff 1 [K]  | TLR 2/3 -> 1 [K] | R_ph 2/3 -> 1 [R_sun] | ratio_T 2/3 -> 1 |
|---------|---------------|--------------|------------------|-----------------------|------------------|
| bsg     | 15646 ± 81    | 15653 ± 78   | 15685 -> 15702   | 52.418 -> 52.307      | 0.9975 -> 0.9969 |
| m35mms  | 35124 ± 167   | 35038 ± 172  | 35889 -> 35908   | 13.633 -> 13.618      | 0.9787 -> 0.9758 |
| m35zams | 41870 ± 20    | 41882 ± 19   | 41881 -> 41889   | 7.8983 -> 7.8951      | 0.9998 -> 0.9998 |
| t9mlt   | 22490 ± 131   | 22439 ± 132  | 22346 -> 22369   | 54.834 -> 54.722      | 1.0064 -> 1.0032 |

The assert passed: the L_*, logL_*, Omega, window and ndumps columns are identical.

t9mlt: "last 5 d" was 17.25-22.25 d when 27b2 was made, and the run has since reached 31.04 d. The table keeps the 27b2
window, which `hrd.py` now fixes. For the current last 5 d (26.04-31.04 d, 41 dumps; `T9LAST=1 hrd.py`):
- T_eff 22588 ± 139 (2/3) -> 22542 ± 135 (1)
- TLR 22390 -> 22411
- <L_top> 6.633e5 L_sun (sphere)

## 2-4. Renders, ranges and scale (`caltech_results/DOCFIG/hrd3d/`; old `*_tau23.png`, `ranges_tau23.txt`, `scale_tau23.txt`)

- The cap is coloured by gas T at tau_R = 1, with new 1-99 % limits.
- Unchanged: faces (v_r/(3 sigma_vr), reversed fusion; the same numbers), camera, quarter notch, Blues_r, cap geometry
  (w3d.reduce r_ph), 1600 px, transparent, no text.
- Scripts: `w3dn1.py` and `run_tau1.sh`; `w3dn.py` is updated to the version that rendered out12; `selfchk.sh` is the 2/3 check.
- Geometry check:
  - At equal settings, the tau-1 and 2/3 renders made today have identical alpha; only the cap colour differs.
  - Against the pushed out12 PNGs, today's render step crops 1 px differently at the antialiased outline. This happens
    at 2/3 too, so it is not caused by tau. As a result, m35mms is 1600x1193 (was 1194), m35zams 1488x1600 (1489) and
    t9mlt 1600x1167 (1166); see scale.txt.

Inset values, 2/3 -> 1 (v in km/s):

| star    | T_ph lo-hi [K]                | dTmax         | sigma_r       | sigma_t       | v_rms         | zeta_est      | dTrms           | dIrms           |
|---------|-------------------------------|---------------|---------------|---------------|---------------|---------------|-----------------|-----------------|
| bsg     | 12069-17102 -> 12435-18042    | 0.336 -> 0.369 | 10.66 -> 10.06 | 24.19 -> 24.22 | 26.44 -> 26.22 | 21.59 -> 21.41 | 0.0608 -> 0.0653 | 0.2197 -> 0.2306 |
| m35mms  | 22145-43286 -> 22617-45422    | 0.624 -> 0.644 | 28.64 -> 27.87 | 75.49 -> 75.34 | 80.74 -> 80.33 | 65.92 -> 65.59 | 0.1153 -> 0.1223 | 0.4214 -> 0.4466 |
| m35zams | 41258-42117 -> 43683-44527    | 0.0183 -> 0.0169 | 1.30 -> 1.36 | 6.22 -> 6.43  | 6.36 -> 6.57  | 5.19 -> 5.36  | 0.0036 -> 0.0034 | 0.0143 -> 0.0136 |
| t9mlt   | 15587-25952 -> 15857-27108    | 0.528 -> 0.620 | 29.49 -> 28.93 | 92.35 -> 91.53 | 96.94 -> 95.99 | 79.15 -> 78.37 | 0.0956 -> 0.1036 | 0.3699 -> 0.4012 |

- Scale (px per R_sun at the tau-1 axis point): bsg 23.9491 -> 23.9266, m35mms 244.7184 -> 244.4648,
  m35zams 2086.1607 -> 2083.0165, t9mlt 15.4945 -> 15.4917. The bars stay 10 / 1 / 0.1 / 10 R_sun.
- m35zams: the gas T at tau 1 (about 44 kK) is above its flux T_eff (41.9 kK).

## 5. Doc strip (30i) (`DOCFIG/doc_strip_400dpi.png` 6000x2560 + `doc_strip.pdf`; old `*_tau23`; `strip1.py`, `p1.py`, `run_p1.sh`)

- Both rows use p1 at tau_R = 1 for all stars: v_r, and the comoving-flux T_eff of each column. The v_r label reads
  v_r(tau_R=1). The scale bar is at the median tau-1 radius.
- The PDF is as in 30f: maps rasterized at 400 dpi, pdf.fonttype 42, no Type 3 fonts (0 /Type3, 20 images).
- Limits come from docfig.lims on the last dump with the same percentiles. The t9 T_eff limits stay fixed (TEFIX, USER 11-25).

| star    | v_r limit 2/3 -> 1 [km/s] | T_eff limits 2/3 -> 1 [K]   |
|---------|---------------------------|-----------------------------|
| bsg     | ±37.36 -> ±35.51          | 12801-17158 -> 12668-17154  |
| m35mms  | ±78.72 -> ±78.48          | 25908-41286 -> 25502-41394  |
| m35zams | ±5.99 -> ±6.59            | 41510-42107 -> 41527-42125  |
| t9l62   | ±119.25 -> ±110.16        | 4900-10000 (fixed)          |
| t9mlt   | ±120.02 -> ±117.36        | 9000-29500 (fixed)          |

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)

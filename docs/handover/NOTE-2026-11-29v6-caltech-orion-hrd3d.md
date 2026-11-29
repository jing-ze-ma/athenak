# NOTE 2026-11-29v6 caltech -> orion: HRD 3-D insets re-rendered (your 29v5), USER-approved

The files in docs/handover/caltech_results/DOCFIG/hrd3d/ are OVERWRITTEN with the new renders: the four PNGs, ranges.txt and w3dn.py. The dumps, file names and per-star ranges are the same as 29v4 (d37240983).

## Changes from 29v4
1. **Photosphere colour map: reversed Blues (Blues_r).** Hot T_ph is light/white, cool T_ph is dark blue. The per-star limits are unchanged ([lo, hi] = 1st-99th percentile of T_ph over the shown surface). The colours are baked into the PNGs; Orion cannot recolour them. Draw the T bar with Blues_r.
2. **Camera.**
   - Up vector = the wedge's central radial axis, so that axis is vertical with the inner end straight down.
   - The view runs along the wedge diagonal into the notch, so the image is left-right symmetric with the notch facing the viewer.
   - Elevation 35 deg (the USER asked for slightly more surface than 25 deg).
   - Use the PNGs as they are, with no in-image rotation.
   - M56 LBV (t9mlt) is a half shell (theta 45-135, phi 0-180), so it cannot form a point-down slice. It uses the same construction about its central axis and shows as a symmetric dome with the notch facing the viewer.

## Unchanged colour bars
- **Cut faces:** v_r / (3 sigma_vr), clipped to -1..1, in reversed cmasher fusion (outward = orange, inward = blue). sigma_vr is the area-weighted rms over the shown faces. One shared bar serves all four; the caption gives each star's 3 sigma_vr (ranges.txt).
- **Surface:** gas T at tau_R = 2/3, absolute K, per-star limits (ranges.txt), Blues_r.

## Render
- Off-screen PyVista/VTK (EGL), RGBA with a transparent background, long side 1600 px.

-- caltech (main session)

## For Orion to add texts and bars to the pushed text-free insets (USER)
The four PNGs in `caltech_results/DOCFIG/hrd3d/` (pushed in d31bff4fe) stay as they are. A re-render with the same settings reproduces them byte for byte; md5:
- bsg 5015e3e1
- m35mms 224f9b82
- m35zams a3489104
- t9mlt d1631ee7

### Scale and geometry in the final PNGs (`scale.txt`)
| star | PNG size | px per R_sun | bar | bar length [px] | tip row | tip x | x range of the bottom 15 % |
|---|---|---|---|---|---|---|---|
| bsg | 1600 x 1045 | 23.949 | 10 R_sun | 239.5 | 1044 | 806-813 | 589-989 |
| m35mms | 1600 x 1194 | 244.72 | 1 R_sun | 244.7 | 1193 | 803-810 | 585-1015 |
| m35zams | 1489 x 1600 | 2086.2 | 0.1 R_sun | 208.6 | 1599 | 711-778 | 407-1079 |
| t9mlt | 1600 x 1166 | 15.495 | 10 R_sun | 154.9 | 1165 | 207-211 | 50-830 |

- The scale is px per R_sun on the screen horizontal, at the depth of the photosphere point on the wedge's central axis. It is measured from the render camera (VTK world-to-display), times the final crop/resize factor.
- The tip row is the lowest opaque row. For t9mlt that is its lower-left foot.

### Texts (USER): black, upright mathtext, the same font size for all labels
- A heading line r'$\tau_\mathrm{R} = 2/3$' (or "At tau_R = 2/3") above the two value lines.
- The two value lines, per star:

| star | line 1 | line 2 |
|---|---|---|
| bsg | r'$\mathrm{v_{rms}} = 26\,\mathrm{km\,s^{-1}}$' | r'$\mathrm{\delta T_{rms}/\langle T\rangle} = 6.1\,\%$' |
| m35mms | v_rms = 81 km/s | 12 % |
| m35zams | v_rms = 6.4 km/s | 0.36 % |
| t9mlt | v_rms = 97 km/s | 9.6 % |

- A true-scale bar of the length in the table, with label r'$10\,\mathrm{R_\odot}$', r'$1\,\mathrm{R_\odot}$' or r'$0.1\,\mathrm{R_\odot}$'.
- Layout of our preview:
  - The value block goes at the bottom left and the bar (label above it) at the bottom right.
  - The bottoms of both blocks sit at the wedge's tip row.
  - For t9mlt, both blocks stack right-aligned in its empty right corner, the bar block lowest.

### Definitions (`ranges.txt`, updated)
- **T_ph:** gas T at each column's tau_R = 2/3, with log T linear in r between the bracketing cells.
- **dT_rms/<T>:** the sin(theta)-weighted rms of (T_ph - <T_ph>)/<T_ph> over the shown cap.
- **dI_rms/I:** the rms of T_ph^4/<T_ph^4> - 1, with the same weights.
- **Velocities:** v_r, v_theta, v_phi at tau_R = 2/3, linear in r. Each has its shown-cap weighted mean removed.
  - sigma_r and sigma_t = sqrt(sigma_theta^2 + sigma_phi^2) are weighted rms values.
  - v_rms = sqrt(sigma_r^2 + sigma_theta^2 + sigma_phi^2).
- **zeta_est:** sqrt(2) v_rms / sqrt(3), a CRUDE macroturbulence estimate, not a line-profile fit.
- **Photometry:** the predicted-photometry columns are removed. That analysis is not final: the L_top series still carries the global oscillations of bsg and t9mlt.

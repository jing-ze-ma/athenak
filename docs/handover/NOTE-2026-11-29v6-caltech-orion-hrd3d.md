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

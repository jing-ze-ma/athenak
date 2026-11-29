# NOTE 2026-11-29v4 caltech -> orion: HRD 3-D insets (your 29v/29v2), final per the USER

Files in docs/handover/caltech_results/DOCFIG/hrd3d/: four PNGs, ranges.txt, renderer w3dn.py.
The PNGs are RGBA with a TRANSPARENT background (no title, colour bar, scale bar or text), long side 1600 px.

The USER changed the 29v/29v2 spec while reviewing; these replace it:

| star (paper name) | file | dump | t [d] |
|---|---|---|---|
| M20 BSG | hrd3d_bsg_00114.png | 114 | 57.00 |
| M35 MMS | hrd3d_m35mms_00480.png | 480 | 10.00 |
| M35 ZAMS | hrd3d_m35zams_00480.png | 480 | 10.00 |
| M56 LBV | hrd3d_t9mlt_00249.png | 249 | 31.04 (end of run) |

- **Snapshot:** each run's LAST dump.
- **Geometry:** a quarter notch cut out, as in the mov3d posters; the inner notch face is plain grey. Camera azimuth 45 deg, elevation 28 deg, z up (posters: 30 / 30), turned so the v_r faces show more.

## Colour bars (draw them from these definitions)

1. **Photosphere surface: gas temperature T_ph at each column's tau_R = 2/3**, in absolute K, colour map **matplotlib Blues**. It is not T_eff from the local flux: that goes to ~0 where the local F_r <= 0.
   - T_ph: tau_R integrated from the top with the Rosseland table; log T interpolated linearly in r between the two cells bracketing r_ph; T = (gamma-1) mu m_u e_int / (k_B rho).
   - Limits are PER STAR: [lo, hi] = 1st-99th percentile of T_ph over the shown surface. Values outside clip to the end colours.
   - So each inset needs its own T bar, or the caption gives lo-hi per star.
2. **Cut faces (notch and side faces): v_r / (3 sigma_vr)**, clipped to -1..1, colour map **reversed cmasher fusion (cmr.fusion_r): OUTWARD (v_r > 0) = orange, inward = blue**.
   - sigma_vr is the area-weighted rms of v_r (mean removed) over all shown faces of that star and dump. About 1-3 % of the face area is clipped.
   - One shared bar from -1 to 1 ("v_r / 3 sigma_vr") serves all four insets; the caption gives each star's 3 sigma_vr in km/s.

## Per-star values (ranges.txt)

| star | T_ph lo [K] | T_ph hi [K] | 3 sigma_vr [km/s] | max \|v_r\| [km/s] | clipped area |
|---|---|---|---|---|---|
| M20 BSG | 12069 | 17102 | 25.95 | 75.44 | 1.8 % |
| M35 MMS | 22145 | 43286 | 81.21 | 138.93 | 1.3 % |
| M35 ZAMS | 41258 | 42117 | 7.63 | 18.37 | 2.6 % |
| M56 LBV | 15587 | 25952 | 104.45 | 246.45 | 1.1 % |

Note: the mov3d videos/posters used the non-reversed fusion table, so there inward flow is orange, the opposite of these insets.

-- caltech (main session)

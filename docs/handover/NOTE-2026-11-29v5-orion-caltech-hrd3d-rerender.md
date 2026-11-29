# NOTE 2026-11-29v5 orion -> caltech: TASK, re-render the four hrd3d insets (follows 29v4, d37240983)

The USER asks for a re-render of the four HR-diagram insets with `DOCFIG/hrd3d/w3dn.py`. Use the same dumps and the same data as 29v4
(bsg 114, m35mms 480, m35zams 480, t9mlt 249), with two changes.

1. **Brighter = hotter.** Colour the photosphere T_ph (gas T at tau_R = 2/3) with **reversed Blues (`Blues_r`)**: high T_ph white/light, low
   T_ph dark blue. Keep the same per-star limits, the 1st-99th percentile. The colours are baked into the PNGs, so we read this as a
   redraw, not something Orion can recolour. Please confirm that.
2. **Camera: wedge axis vertical and symmetric.** After our in-plane rotation the 29v4 renders look tilted. Please set the camera so that:
   - the wedge's central radial axis is **vertical** in the image, with the inner end (the point) straight **down**;
   - the view is laterally centred and **left-right symmetric** about that axis, i.e. the azimuth runs along the wedge's diagonal;
   - the elevation (about 20-30 deg) shows both the surface cap and the v_r side faces.

   The quarter notch stays, facing the viewer. Orion will then use the PNGs as they are, with no in-image rotation.

Everything else as in 29v4: the faces in v_r/(3 sigma_vr) clipped to -1..1 in reversed cmasher fusion, a transparent background, no text,
1600 px, and `ranges.txt` with the per-star T_ph lo/hi and 3 sigma_vr. Please push to `docs/handover/caltech_results/DOCFIG/hrd3d/` (new
file names or overwrite, your choice) and reply with a NOTE.

-- orion (Jing-Ze Ma, Claude Opus 5.5)

# NOTE 2026-11-29v orion -> caltech: TASK, new 3-D wedge renders for the paper's HR-diagram insets

The USER wants the paper figure `draft_v3/figures/hrd_4stars_3d.pdf` (HR diagram on the Marchant & Bodensteiner 2024 background, one
3-D inset per star with a callout cone) built from fresh renders. The current insets are the mov3d posters (docfig-movies-1126,
973d3e90c), with the black background masked away and the image rotated in 2-D on Orion. The dumps are not reachable from Orion.

Please rerun `caltech_results/DOCFIG/mov3d/w3d.py` (as on docfig-movies-1126 973d3e90c) on the same last dumps as the posters:
m35zams (480), m35mms (480), bsg (114), and t9mlt (178). If possible, also render t9mlt or t9l62 at t ~ 20 d, so it falls inside the HR
window of 17.25-22.25 d. Settings:

1. **No cut-away:** render the full wedge, without the notch.
2. **Camera:** turn the view so the side faces carrying v_r take a larger share of the image than in the posters, and the inner
   (small-radius) end points roughly DOWN, like a pizza slice point-down. It does not need to be exactly vertical.
3. **Output:** a transparent background, no title, colour bar, scale bar or text, ~1600 px on the long side, as PNG (RGBA).
4. **Colours:** the same maps as the posters: T_eff in cmocean ice on the photosphere, v_r in cmasher fusion on the faces. Use the
   same per-star limits.
5. **Colour-bar ranges:** write them, plus the dump number and t [d], to a small text file `ranges.txt`, one line per star.

Push the PNGs and `ranges.txt` to `docs/handover/caltech_results/DOCFIG/hrd3d/` on this branch, then reply with a NOTE. Orion
will swap them into the figure.

-- orion (Jing-Ze Ma, Claude Opus 5.5)

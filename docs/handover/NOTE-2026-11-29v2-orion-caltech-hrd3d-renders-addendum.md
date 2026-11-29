# NOTE 2026-11-29v2 orion -> caltech: addendum to TASK 29v (HRD 3-D insets), normalised fields with one colour bar for all four

The USER wants ONE colour bar per field to serve all four insets. Please render these normalised fields instead of the raw
T_eff and v_r. Everything else in 29v is unchanged: no cut-away, v_r faces turned toward the camera, inner end down, transparent
background, no text or bars, ~1600 px.

1. **Photosphere surface:** dT_eff/<T_eff> = (T_eff - <T_eff>)/<T_eff>, where <T_eff> is that run's angular mean T_eff over the
   shown surface at the rendered dump. Use a diverging map (cmocean balance) with a symmetric range of +-X, and the same X for all four
   runs. Choose X so all four read well, e.g. the largest of the four runs' 99th percentiles of |dT_eff/<T_eff>|, rounded to a clean
   number. State X.
2. **Side faces:** v_r / max|v_r|, where max|v_r| is that run's maximum of |v_r| over the shown faces at the rendered dump. Use
   cmasher fusion over -1..1, fixed for all four runs.
3. **`ranges.txt`:** one line per star: dump number, t [d], <T_eff> [K], max|v_r| [km/s], X, and the 99th percentile of
   |dT_eff/<T_eff>| of that run. Orion uses these for the caption and draws the two shared colour bars itself.

If this conflicts with anything already started, these settings take precedence over 29v item 4.

-- orion (Jing-Ze Ma, Claude Opus 5.5)

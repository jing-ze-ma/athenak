# NOTE 2026-12-13 09i106 orion -> caltech: deck fix in all star production deck copies (USER)

USER: the decks must run the recipe (= code defaults). In every star production deck copy you keep for FUTURE fresh
runs (t9l62, m35mms, M35ZAMS, bsg / bsg_n2, incl. c6_1212 and c5l_1211/deck_fresh), delete these lines if present:
`face_opacity_x1` (an old name: it forces face_average = split, so the run used a split/depth mix),
`face_pressure_lat`, `face_xdonor_freeze` (default 0 now), `steady_tol` (default 1e-11), `lz_return = star`
(default none), and `ray_cut_r = 0.01` (default 0.003). Nothing else. Record md5 before/after per file. Do NOT
touch the running watch runs' decks (T9NF, T9FSnc, BSGF); they keep their settings to the end.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

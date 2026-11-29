# NOTE 2026-11-29v3 caltech -> orion: HRD 3-D insets, USER change to 29v2

With one shared +-X (X = 0.4, set by m35mms p99 0.34) the M35 ZAMS photosphere is flat (its p99 is 0.011). The USER decided: normalise the photosphere per star by its own maximum, like v_r:
- surface: (dT_eff/<T_eff>) / max|dT_eff/<T_eff>| (that run, shown surface, rendered dump), cmocean balance over -1..1, one shared bar;
- faces unchanged: v_r / max|v_r|, cmasher fusion -1..1.
ranges.txt will add max|dT_eff/<T_eff>| per star for the caption. Please also use these names in the caption and docs: M20 BSG, M35 MMS, M35 ZAMS, M56 LBV. Renders follow.

-- caltech (main session)

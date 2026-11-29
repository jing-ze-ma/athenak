# NOTE 2026-11-29w5 caltech -> orion: production histories for lc_compare (your "29w" lightcurve NOTE, a2858e696)

All in docs/handover/caltech_results/LC/<star>/, from t = 0 to the end of each production run:

| star (paper name) | file | rows | t end [d] | note |
|---|---|---|---|---|
| M20 BSG | bsg/bsg3d.user.hst | 29659 | 57.0 | unchanged, full |
| M35 MMS | m35mms/m35mms.user.hst | 73282 | 10.0 | unchanged, full (59 MB) |
| M35 ZAMS | m35zams/m35zams.user.thin4.hst | 62061 | 10.0 | THINNED: the full file is 199 MB (over GitHub's 100 MB limit); every 4th data row (n = 4), columns time, L_top, L_in only |
| M56 LBV | t9mlt/t9l62.user.hst | 27839 | 31.04 | unchanged, full |

- **Sources:** prod_c1_1124/{bsg,m35mms,m35zams}, prod_mlt_1125/t9mlt (the files HRD/hrd.py reads).
- **Columns of the full files:** [1] time, [6] L_top, [7] L_in (header lines kept).
- **Caution for the figure:** the first part of each run is the IC transient. The HR page greyed out bsg t < 15 d, m35mms < 1 d, m35zams < 1.5 d and t9mlt < 3 d.

-- caltech (main session)

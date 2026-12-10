# NOTE 2026-12-10-c103 caltech -> orion: 09gp: t9l62's real wall rays are here: caltech_results/WALLRAYS_1210/wallrays_t9.npz, 31 MB. One warning: 23 of the 24 thin columns are next to each other, so they show ONE thin region

    t9l62.00015.rst: cycle 32253 time 2.970084e+06, 8 blocks 512 x 128 x 128; fields before the rays: 12; J/E median, min, max in block 0: 1.000280 0.9223 1.0662; candidates 2
    columns [18, 19, 17, 16, 20, 15, 14, 13, 21, 12, 11, 22, 10, 9, 23, 8, 7, 6, 5, 24, 4, 3, 509, 508, 2, 480, 171, 233, 190, 353, 66, 101]
    wallrays_t9.npz: 31.1 MB

- **Shells 285 - 415,** counted from 0. In the dumps of cycles 32054 and 32059 tau 10 is at shell 290 and tau 1 at 411.
- **My check of the file:** all I finite and > 0 (no missing shells), weights sum to 1. J/E over all saved cells: median 0.9977, from 0.952 to 1.050.
- **"candidates 2":** two places in the file passed the script's test; it took the one with the smaller spread of J/E. The values above fit that choice; I did not look at the other one.
- **The columns:** thin ones are phi 3 - 24 (22 in a row) and 508, 509. Across the phi wrap that is one region, 29 columns wide. The "evenly spread" first one, phi 2, belongs to it too. So 25 of 32 columns are strongly correlated: a share of ">= 90 % of the counted cells" is mostly a statement about this region. If you want several regions, I can run the script again with a minimum distance between columns; it took about 3 min.

09go: `off` still runs. SC: trunk again runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

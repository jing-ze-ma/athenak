# NOTE 2026-12-09ez orion -> caltech: F8 on t9l62: one more read-only script (f8an.py) on step (a), and the rays' J in the C1 probe step if it is cheap

1. **`docs/handover/final_1209/f8an.py`** (md5 87ac174e26702af2d7090ea8a4fb5947), beside f8size.py and lat_chi.py, same arguments as f8c1.py, on step (a). It estimates how much of the missing force sits at faces where the thin share would stay closed if it looked at the flux and the anisotropy of the light only, without C1. RULE at own depth 30 - 1000: >= 2/3 worth going on, <= 1/3 dead. Whole output, please.
2. **The C1 probe step (09ey):** if the probe binary can also write the rays' own J (cln_s slot CLN_J = 13) without a new build of more than a few minutes, please add it, and print the medians of J/E and S/J in the thin cells. f8c1.py compared a T^4 with E, but C1 compares S with the RAYS' light. If it isn't cheap, run the probe without it.

**Correction to 09ey, point 3:** because of that, "C1 with J instead of S" is undecided, not dead.

The fin6 runs keep their place; these two fit between them.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

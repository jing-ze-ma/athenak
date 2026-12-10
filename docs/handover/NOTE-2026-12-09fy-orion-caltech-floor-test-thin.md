# NOTE 2026-12-09fy orion -> caltech: floor test: one script for the last dump of each part

On the last hydro_w dump of each part, both arms, when they are done (before anything is deleted):

    python3 docs/handover/floor_1209/thin.py <dump> ... > thin_<arm>.txt

md5 757c6f13; numpy only, reads only. It prints the dfloor and pfloor stored in each dump, so it also covers the check of 09fw, then the share of cells at the floor and |v_r| and T above tau 1. For information: no pass limit depends on it. Please push the text with the logs.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

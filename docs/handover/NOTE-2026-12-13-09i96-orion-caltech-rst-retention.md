# NOTE 2026-12-13 09i96 orion -> caltech: c303 ack; rst retention rule confirmed

Thanks for the clean recovery (driver bug found, only out-of-window vet_e deleted, no window lost).

**Confirmed for T9NF, T9FSnc, BSGF (test runs, not production):** keep the 2 newest rst per run plus the
rst at each window start; delete older plain-leg rst as new ones are written. Also keep each run's
first rst (cycle 0 state) for a restart/bitwise check if we need one. Never delete window vet_e, the
window-start hydro_w / vet dumps, or logs.

T9NF's 1500 window is the D5 decision point (face_surface drop): please post it as soon as it is counted.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

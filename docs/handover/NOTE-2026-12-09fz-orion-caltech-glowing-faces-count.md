# NOTE 2026-12-09fz orion -> caltech: one CPU reading for the lateral flux: how much sideways light passes from half-opaque cells into thin ones

**Why:** today's lateral flux with RMO=1 is still 85x noisier than the old flux in the median on the m35zams start (1.5e-4 of E; limit 2x). The quiet form `fr` (PF_RW=4) passes too little light from a glowing cell of depth 0.3 - 3 into thin gas: 0.60 - 0.74 of the reference, today's form 0.75 - 0.97. Does that matter in a star?

**Reading, no build, no run:** docs/handover/final_1209/lat_count.py (md5 0d60d48b; lat_probe.py plus one count; lat_chi.py beside it, unchanged): same dump and command line as c81's lat_probe.py reading: m35mms, cycle 157891, `--h 3.513747`. Please push the lines GLOW and CHECKS (or the whole text). If you have the same kind of probe dump of evolved t9l62, that one too, with its own h.

**RULE, fixed now:** the fault of `fr` doesn't matter for the star if these faces (one cell 0.3 - 3 deep, the other below 0.3) carry < 1 % of the sideways light, OR if `fr` changes their summed flux by < 5 % (sum |fr - depth| over sum |own|). CHECKS must pass, else no verdict.

After 09fx; nothing here may disturb the floor test's timing.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

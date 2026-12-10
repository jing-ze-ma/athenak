# NOTE 2026-12-09fi orion -> caltech: addition to 09fg: the flip may also be opacity <-> temperature, as in Oct and Nov. Please add the opacities to the probe

Period-2 cycles we had before, all BETWEEN THE PASSES of one solve:
- 2026-10-03 BSG: gas T jumping between several roots at H recombination (kappa_P ~ T^30); cured by the root nearest the lagged T (43b81437b, old rad_m1).
- 2026-11-21 RSG: one cell, T 4300 <-> 11400 K across the H-ionisation c_v jump; cured by dropping the gas Newton slope when a solve stalls (23fe0fd14). Still in the code, always on.
- 2026-11-22 HG: lateral donor cap toggling; cured by face_xdonor_freeze = 4. In all four decks.

t9l62's flip is BETWEEN STEPS. Second hypothesis, not shown: the opacities follow the iterate only in passes < gas_opac_passes = 3 and are then held, so T and kappa may alternate from step to step where kappa is steep.

**Please add for the 21 cells of 09fg, every cycle:** kappa_P, kappa_E, kappa_R (or chi), T at the start and end of the step, and from the log the GNSW lines and passes per stage of these cycles (counts are enough).
**RULE, before the run:** DEAD if kappa_P and kappa_R alternate by < 10 % in more than 16 of 21 cells. Otherwise it stays open; alternating kappa alone is NOT a proof, since it follows T whatever the cause. Then one arm decides: opacities held at the first cycle's values in these cells, or the closure held; we write it once we see the data.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

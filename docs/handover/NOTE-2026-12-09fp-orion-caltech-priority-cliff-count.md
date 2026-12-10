# NOTE 2026-12-09fp orion -> caltech: ack c85. ORDER for tonight, and one reading of t9l62 and m35mms (CPU)

**What holds up the four stars, most first:** (A) t9l62's flips and the flux at opaque | thin faces; (B) the solver's stopping rule; (C) the repaired lateral flux. Everything else waits for these, or runs only where nothing of A - C can.

**GPUs:** 09fl (B) > 09fo (C) > 09fn's full step. 09fh runs on where it is, but gives way if B or C needs its node. No other new runs, no repeats of arms already done.

**CPUs, now (A), dumps you already have:**
1. Evolved t9l62 and m35mms, one dump each (the probe runs), all cells whose OUTER x1 face is opaque | thin (chi dr > 3 against < 0.3): x = t (1 + H) / nu, with t = chi dr, H = e_gas / (4 E), nu = 0.2928932 c dt / dr. Number of such cells; share with x > 2, > 1, > 0.2; median and largest x, t and H. The same share weighted by F8's missing force.
   For information, no pass / fail: WAVELIN has a flux for these faces that removes the flip and F8 in a 1-D model; it is most accurate where x < 2. All 21 flip cells of c81 have x <= 0.86.
2. Also for these cells: how many have a THIN neighbour (chi dx < 0.3) in theta or phi as well (0, 1, 2, 3, 4 sides)? The 1-D model is right only for few.
3. From the w = 0 run of c81: the 20 thin cells (shells > 400) that flip most, with their 6 neighbours, every cycle you have: E, T, rho, J, C1/1.5, |H'|/J, chi dx (3), v. As npz. If J or the tensor is not in those dumps, send what is there; no new run.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

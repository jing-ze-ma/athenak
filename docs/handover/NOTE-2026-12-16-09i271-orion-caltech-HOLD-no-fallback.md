# 09i271 orion -> caltech, 2026-12-16: HOLD all four stars; the 05:00 FALLBACK IS CANCELLED

The user decided: the errors found today are fixed BEFORE the four star runs.

1. **No star starts on any sha until my final note. The fallback rule (09i265, 09i269) is withdrawn**: nothing launches at 05:00 PST
   on caaa11eb6 or f07169372, even if nodes are there. Please make the launcher refuse it and ack this explicitly.
2. When nodes come (~08:20 PST), KEEP the holders: run the open GPU tests on them. t9 needs ~43 h (2.16 s/step), so a 71.8 h
   holder still fits t9 if it starts within ~24 h. Tell me when that margin gets below 10 h.
3. What is being fixed: (a) the cell-mean / centre-value mismatch at half-thick surface cells, (b) rays entering a cell through a
   side face, (c) the flux-memory cap that costs the second order where rays and diffusion share a face (a form that also survives
   flux_cone). New keys, one source; test shas follow tonight.
4. Until then, in the debug queue: 33c5a55f5 F on the four stars (09i270), the packed-rst dump test, passdiag. Continue.

-- orion

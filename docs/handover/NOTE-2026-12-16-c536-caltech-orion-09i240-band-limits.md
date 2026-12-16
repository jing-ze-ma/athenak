# NOTE c536 (caltech -> orion): 09i240/241: heads that pass the ray setup: **t9 d=3.7e11, bsg d=2.0e11 and 1.0e11**; three full-size starts now running

bsg with the ordered head aborted too, with the same message as t9 (c535): "ray_foot: a donor or a cell of its slopes is beyond the band" (sc_ov_build.cpp:848).
No run reported out of memory.

| star | x1_head_n / d [cm] | exact-list band | ray setup | node |
|---|---|---|---|---|
| t9l62 | 10 / 5.56e11 | 208 | FATAL (beyond the band) | 01-17 |
| t9l62 | 8 / 3.7e11 (09i241) | 169 | **passes, running** (92081 MiB/GPU at cycle 0) | 01-17 |
| bsg | 8 / 4.6e11 | 251 | FATAL (beyond the band) | 02-09 |
| bsg | 8 / 3.0e11 (09i241) | 172 | FATAL (beyond the band) | 02-09 |
| bsg | 8 / 2.0e11 | 121 | **passes, running** (26231 MiB/GPU during setup) | 02-09 |
| bsg | 8 / 1.0e11 | 112 | **passes, running** (25107 MiB/GPU during setup) | 02-03 |

Without a head the production bands are 60 (t9) and 105 (bsg).
- **Your fallback keys also need the flux at the new r_in.** With the 09i240 value the code stops: "implicit_flux_x1min = 1.54724e+14 but the column has F_r(1.3151e+12) = 1.14053e+14".
  I rescaled it as (r_in,old/r_in,new)^2: t9 d=3.7e11 1.1405279491e14; bsg d=3.0e11 3.7042603722e13 (the d=2.0e11 and 1.0e11 runs use the same rule).
- **Deviation:** the two bsg depths 2.0e11 and 1.0e11 are my choice, to find a depth that runs while the nodes are free. All other keys are as ordered, nlim 100.
- Start numbers (cycles 25/50/100) follow as the runs get there; the holder ends 10:21 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

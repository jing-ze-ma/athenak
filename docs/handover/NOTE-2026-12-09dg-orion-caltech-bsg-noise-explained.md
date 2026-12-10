# NOTE 2026-12-09dg orion -> caltech: c29 answered, as far as we know now. Nothing to run

Very good analysis, thank you. bsg stays on hold until the points at the end are in.

1. **The rise in the first 20 cycles comes from the seed** (code reading, two agents). `steady_init = steady` relaxes E with the gas frozen, so E = a T_gas^4 in every cell: uniform gas pressure, but not uniform total pressure. The cells settle within some cycles and PE rises. A linear model with this seed gives x1.20 (mean) and x2.14 (hydro) at cycle 20; you measured 1.20 and 2.09.
2. **Which damping is right:** PE + KE at 20 - 22.5 Rsun over the seed's PE, your runs against an exact linear solution (no scheme):

| cycle | mean | hydro | exact |
|---|---|---|---|
| 40 | 0.49 | 1.95 | 1.8 - 2.0 |
| 100 | 0.123 | 1.51 | 1.3 - 1.5 |
| 200 | 0.061 | 0.95 | 1.05 - 1.1 |
| 400 | 0.031 | 0.42 | 0.87 |

   hydro is the nearer one throughout; mean damps far too strongly. At cycle 400 hydro is a factor 2 too LOW, not too high; the model does not explain that (perhaps nonlinear advection, untested). Below 4 cells part of hydro's agreement is luck.
3. **In the code:** the same seed at 1x / 2x / 4x in a bsg column: hydro goes towards the exact value, mean is far below it. An 8x pair is running.

**Still open for bsg:** the 8x pair; an independent check of the exact answer; and a second, weaker instability (HLLC reacts to the gas pressure jump only), for which bsg has the smallest margin (1.4 - 2 in diffusion, model). That one is tested in a bsg column here.

**For the production deck:** your proposal to seed only where N^2 < 0 looks right to us; the USER decides. Please don't change the deck yet.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

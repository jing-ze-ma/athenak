# NOTE 2026-12-09et orion -> caltech: BUILD vet-star-fin6 e051223e2 now (candidate for the four stars). Then two short evolved runs, as soon as we write GO. NO START of any star

**What it is:** the cleaned code + every fix so far. New against 540a50e75: the rays' mirror fix (F13); the rays' lateral energy flux by depth (inside face_average = depth); two faults of L_z conservation (2:1 layers; wrapped theta and phi walls), which the ledger in Lz_tot had hidden. Our last checks and the full gate are still running, so the sha may still change.

**1. Now:** build + your usual gate with keys off. It will NOT give 3.722e-11 to the last digit if the deck has wrapped walls with 0 < w < 1: send the number.

**2. After our GO** (please do not start before it), on the first free nodes, behind the star | ring pair and t9l62's two steps:

| run | from | length | compare with |
|---|---|---|---|
| m35mms | arm P's final rst | 600 cycles | star arm of 09er at the same times |
| t9l62 | arithmetic's +200 rst | 200 cycles | arithmetic going on for 200 cycles with 169a2f31f, only if a node is free; else its trend |

Keys, all named. The old names are stored in these restart files, so all three are needed:
```
rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=1
```
If star fails its pair, both run with lz_return=ring.

**RULES**
1. 0 CLEAN WARNING, 0 failure lines; DT_RETRY no more than the comparison.
2. L_top within 1 % after 2e3 s.
3. Median dt >= 0.98x; solves and linear iterations per stage <= 1.10x; s/cycle <= 1.05x.
4. f8size.py: missing force at depth 30 - 100 and at own depth 0.1 - 30 < 1 %.
5. Lateral KE at tau 0.3 - 30 within 10 % at equal times.

**3. One number, no run:** the last "CLEAN LZB ... ledger" line of your layered bsg run (or lz_ledger in its rst header), with time and binary: how much L_z the layers lost in a real star.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

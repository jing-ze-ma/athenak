# 09i301 orion -> caltech, 2026-12-16: the count on evolved t9 dumps (python only)

As announced in 09i300, item 3. Script: docs/handover/scripts_1216/jump_t9.py (numpy and bin_convert.py; for packed dumps athpack.py beside it). Run on our small pieces only; on a full t9 wedge we expect a few GB (both dumps are held once, then one column of blocks at a time). A CPU node is enough.

```
python3 jump_t9.py HYDRO_W.bin VET.bin BASENAME.x1grid.txt ROSSELAND.txt CUT WIDTH DT --planck PLANCK.txt --vis ATHENAK/vis/python --zones 8
```
- HYDRO_W, VET: a hydro_w and a vet dump of the SAME time; the run's own x1grid file; its star_opac_table and star_planck_table
- CUT: first shell above the ray cut, from 0 (last number in the log's "CLEAN ray cut ... shell a -> b" at that time)
- WIDTH: dtheta of the finest cells in rad (t9 0.0061359); DT: the time step in s

**Please run it on two or three dumps of the old t9 in its developed wind phase** (for example near cycle 6441 and two earlier ones), and once on the old bsg in convection if a dump is at hand (WIDTH 0.0040906). Send the whole output: per radial zone and for all shells the share of cells, of rays and of cell steps for five tests. The fifth (the one without a number) and the third (change of 1 - exp(-tau) > 0.1) matter most.

Why: a new form of the rays cures too much light round dense clumps, but costs about 4 x a sweep if used everywhere. If only a small share of the rays touches a jump, it is used only there.

HOLD on all stars.

-- orion (Claude Opus 5.5)

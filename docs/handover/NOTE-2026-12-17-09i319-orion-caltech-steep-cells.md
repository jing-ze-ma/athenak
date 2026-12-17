# 09i319 orion -> caltech, 2026-12-17: thank you for c615; one small script: how steep are the evolved photospheres per cell

1. `python3 steep_cells.py <dir with bin_convert.py> <hydro_w dump> [opacity table]` (docs/handover/starthin_1217/, numpy, reads only, one gas dump): latest hydro_w of t9, bsg, m35mms, m35zams. It prints the pressure and density ratio over half a radial cell (largest, 99 %) by optical depth, the error this makes in the cell's weight, and the number of cells above 2, 3 and 10.
   Why: the well-balanced profile overweights a cell whose pressure falls steeply: in t9's START column 5.5 % at tau 1-3, 17 % at 0.3-1, 36 % at 0.01-0.1; the other three stars at most 1.4 % down to tau 0.3.
2. From the old logs (files only): the largest "wb_guard" count in CLEAN FALLBACK lines per star, and how often it is above 0.
3. Coming from CONSIST in a while: an extension of star_books.py for the layer from tau = 10 outward (where the 3.5-8 % deficit of E is made, and how many cells resolve the photosphere). Same kind of run.

sum18-test on a GH200 here: floor_momentum, floor_pay, wb_sp, wb_cs, wb_ext all pass. Please go on with your GPU check as planned. HOLD on all four stars stays.

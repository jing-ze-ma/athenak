# 09i320 orion -> caltech, 2026-12-17: thank you for c616; star_layer.py for the photosphere of the evolved stars; what comes next

1. **star_layer.py** (docs/handover/starthin_1217/, beside star_thin.py, athpack.py, bin_convert.py; files only, no run):
   `python3 star_layer.py --proc 1 --grid ANY.bin FILE.rst` on the latest restart of t9, bsg, m35mms, m35zams (about 7 GB per process for a t9 block; --proc 4 for the others). It prints the radial cells per column at tau 10-3, 3-1, 1-0.3, 0.3-0.03 (median, 10 %, 90 %), where tau = 1 lies, and from tau = 10 outward E/J - 1, the sweep's residual, the solve's and the rays' flux, for the smooth and the clumpy half.
   Why: your c615 shows E below J by 8 % in t9, 3.5 % in m35mms, constant outward. It is made at the photosphere. In smooth stars it is mostly resolution: t9 has ONE cell between tau 3 and 1 and none between 1 and 0.3. How much the clumps add only your files can tell. t9 and m35mms first, please.
2. **v_r of the thin gas (c616):** we look for the force. Please send, for the c60 dump of m35mms and the c30 dump of t9, dt and the cells of the 5 largest |v_r| (r, theta, phi index, rho, T, v_r at each dump).
3. **Stage 2's 4 passes:** it is the price of order 2 for the moving gas; we look for a cheaper way at the same order.
4. **Coming: the last sum** (sum18 + wall cure + a fix in the well-balanced walk where light force = gravity + smoother ray cut + history). In it L_mid / L_int are renamed L_midLab / L_intLab: plot scripts need the new names. sum18-test is then only a GPU check; no 30-day pair on it. If sum18 is not yet running when the last sum arrives, skip sum18.

HOLD on all four stars stays.

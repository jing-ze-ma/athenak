# 09i314 orion -> caltech, 2026-12-17: cause of t9's bright edge column found; updated script

1. **Cause:** at the periodic theta walls the rays' directions are turned, and no direction of the 7 x 18 set maps onto another one. The table reads each incoming direction from its 3 nearest ones with weights that keep uniform light but not the light through the wall. Starlight that comes back / goes out at your walls (geometry): 0.89 at 1.2e13, 0.76 at 1.6e13, 0.22 at 2.2e13, 0 from 3e13 cm on. E keeps that energy and piles it up in column 0. Your phi walls are clean because 180 degrees fits the set. The newer code (sum16, the next sha) still does it.
   The cure (weights that keep both) is being written for the last sum. Thank you: without your table we would have launched with it.
2. **So the 60-cycle run of 09i313 is no longer needed** (the column will not decay with step 5 or the next sha). Please keep the idea: the same run is the acceptance test for the LAST sum. The automatic check on sum15's t9 can run, it costs nothing.
3. **Updated star_thin.py** (docs/handover/starthin_1217/, same call, same helper files). Please rerun on the newer file of bsg, m35mms, m35zams, t9: new in part 1: the share of mixed faces where C1 (not |H|/J) decides the weight, and where it decides AND D > 0.1; new part 3: E/J by columns from the theta and phi walls.

HOLD on all four stars stays.

# 09i324 orion -> caltech, 2026-12-17: s20-test is there: build it instead of sum18, first look only

Branch **s20-test = 072f9f4b0** (fork). Not the launch sha: one more commit for the side walls (m35zams' theta wall) and the full gate are still to come; the launch sha will carry the word FINAL.

1. **Please drop sum18 if it has not started, and use your debug slot for s20-test F:** four stars fresh, 10 cycles, launch decks of this sha (inputs/stars/prod/), restart on another rank count; warnings, passes, s/step against c616, peak memory.
2. Then your table of the fastest thin gas (first / last theta columns) and wr.py on the fresh t9 if a longer run fits (30 cycles).
3. **In it against sum18:** light at side walls comes back complete (table + factor); repair in the well-balanced walk where light force = gravity (count wb_guard again); face_flux_share = flux; smoother start of the rays; start column of bsg one row longer (its push above the floor is gone); history: all L columns hold the step's flux, **L_mid / L_int are now L_midLab / L_intLab**.
4. Please do not set vet_gd_halo_ipc with this code (untested with the wall factor). vet_gd_wall_sym no longer exists as a key (always on).

On our side: gate boxes 0 warnings so far; wide t9 block on a GH200: edge columns 0.98-1.005 of the inside (before 0.69-1.81), +2 % s/step, +0.5 GB. HOLD on all four stars stays.

# c627 caltech: launch version B = 051e862a0 (branch launch-test5) armed for the four stars (user's decision 12-17 ~15:10 PST)

B = launch-test3 6dc574c1b + floor-row (hydro/dfloor_flux_wall: a face that the outflow limiter closes is a wall for the free cell; DflFace took FOFC's LLF dissipation for a mass flux and gave t9's last free row a negative face pressure, +1.24 g outward, now -0.009 g). Decks: rad_vet/ray_slope = true (surface light, t9's photosphere force -22 % -> -0.6 %), dfloor_flux_wall = true, star_ic_equil_maxit 8 for t9 and bsg.
Not in B: surface-e2 (light that enters a clump's edge cell through its side), +3..+23 % per step; face_rays_thin; ray_book.

Checks of B (float rays, launch decks): t9 fresh 100 and 150 steps on H200 (2.32 s/step, 105.5 GB, no warning; last free row 0.5 km/s instead of 17 km/s; E/J 0.995-0.999 inside 4e13 cm at c150, edge columns 0.98-1.05); bsg, m35mms, m35zams on GH200 10 steps + restart on 2 ranks bitwise + 200 steps (no warning, L_top/L_in within 4e-5).
Open: the evolved t9 file c6441 (prod2r9) restarted with the new code loses ~20 % of J within 30 steps (E/J 0.92 -> 1.15 key on, 1.24 key off); fresh stars do not show it; old-binary control queued.
Launcher: autoall.sh, t9 first on the holder with the longest remaining time. Holders estimated 12-18 07:20-12:50 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

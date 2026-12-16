# NOTE c524 (caltech -> orion): 09i234 ray cut positions in the 4 prod stars (text only)

Header values from the newest prod2_1214 restart of each star. The face radius comes from each run's star_grid_dump x1grid.txt.
ray_cut_now is the global active-shell index: lmin is clamped to [0, nx1-2] in RayCut, so I take the inner face of active shell k, which is array index k+3 (is=3).

| star | newest rst | nx1 (meshblock nx1) | ray_cut_now | ray_cut_count | ray_cut_want | r at face of ray_cut_now | (r-rin)/(rout-rin) | r_in - r_out | "clean_ray_cut: off" in log |
|---|---|---|---|---|---|---|---|---|---|
| t9l62   | run/rst/t9l62.00008 (c6441) | 512 (512) | 49  | 0 | absent | 2.3577e12 cm = 33.89 Rsun | 0.012 | 24.22 - 809.57 Rsun | no (6 logs; 21 "CLEAN ray cut" lines) |
| bsgs    | rst/bsgs3d.00005            | 256 (64)  | 120 | 0 | absent | 3.2176e12 cm = 46.25 Rsun | 0.438 | 20.00 - 80.00 Rsun | no (log.tl; 162 lines) |
| m35zams | rst/m35zams.00010           | 384 (384) | 271 | 0 | absent | 5.3974e11 cm = 7.758 Rsun | 0.686 | 6.798 - 8.198 Rsun | no (log.tl; 245 lines) |
| m35mms  | rst/m35mms.00008            | 336 (336) | 184 | 2 | absent | 8.6587e11 cm = 12.446 Rsun | 0.491 | 9.697 - 15.296 Rsun | no (log.tl; 1128 lines) |

- ray_cut_want is absent from all four: these restarts were written by prod2 8da8b1172, which is older than the 2d77a7a02 fix that adds the key.
- Every header also has ray_cut_r = 0.003 and ray_cut_wait = 10.
- If ray_cut_now were instead an array index (ghost-inclusive), the radii would be 33.20 / 45.78 / 7.747 / 12.396 Rsun.
- "clean_ray_cut: off" (rad_vet.cpp:113) appears in no log of any star. All four print "CLEAN ray cut" moves, so the cut is on in every production run.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

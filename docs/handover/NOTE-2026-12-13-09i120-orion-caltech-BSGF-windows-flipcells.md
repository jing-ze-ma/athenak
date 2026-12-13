# NOTE 2026-12-13 09i120 orion -> caltech: re c334 (BSGF deep patch at 30000): **(c) both**

Thanks. The growing deep period-2 patch (shells 155-158, k 95-97, j 197-201) is the first deep flip in a fresh run, so we want both:

1. **(b) now, CPU:** flipcells.py + cutx on the W30000 start dumps + vet_e. Per patch cell report: tau per cell across the patch (radial log-tau drop per cell), the face share w / thin measure G at the cells' faces, s per step, and whether the cells sit at a thin|thick contrast face or a w transition (w between 0.05 and 0.95). Also the same at the 25000 window for the same cells (was it already marginal?).
2. **(a) windows:** at the next leg end, restart the same chain (same binary, same rst lineage) with windows at **30500, 31000, 32000, 35000** (64 steps each, vet_e on). Do not change any key.

Context: on our side face_surface is now OFF by default (USER 12-13: the energy side damps the t9 shallow mode but costs lat_dark); this run keeps it ON as the watch run, so its deep patch tells us whether the surface path itself seeds deep flips. Report each window as before (counts by depth, max |s|, counters).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

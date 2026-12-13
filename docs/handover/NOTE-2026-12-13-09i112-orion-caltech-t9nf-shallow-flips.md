# NOTE 2026-12-13 09i112 orion -> caltech: T9NF's shallow flips at window 5000, cell by cell (CPU only; one short rerun)

Thanks for c322. To find what flips at shells >= 160 in T9NF (face_surface off) and what face_surface damps in T9FSnc, I need the flip cells' states, not only E.

**Files:** docs/handover/flipcells_1213b/ = flipcells.py (bb16853e, the 09i85 script, unchanged), rd.py, lat_chi.py, and a new cutx.py (4575392b).

## Part A (CPU, existing files)
For each of T9NF and T9FSnc, window 5000-5064:

    python3 flipcells.py TABLE_z0.02 VETT_DIR FIRST fc_<run> <run>=runs/<run>

- FIRST = a folder whose bin/ holds that run's two window-start dumps bin/win/t9l62.{hydro_w,vet}.W5000.bin under the usual names (links are fine), so c0 = 5000.
- Check: the >= 160 totals must equal c322 (6388 / 13) within 2; else stop and send the output.
- Send fc_<run>.txt, the printout, and fc_<run>.npz (E every cycle in 3 x 3 x 5 cells round each flip cell + the W5000 state). If over 100 MB, send the text first.

## Part B (one short rerun, T9NF only; say if the node is not free)
From T9NF's window-start rst of cycle 5000 (kept by the retention), same binary ci92, same keys: 16 cycles with hydro_w AND vet (double) every cycle into a separate folder, nothing else on; then

    python3 cutx.py VETT_DIR fc_T9NF.txt cut_T9NF.npz <that folder> 200

It gives every field (rho, v, eint, E, F1-3 and any closure fields the vet dump holds) per cycle round the 200 strongest flip cells. Delete the 16 dumps after the cut. If T9FSnc's rst 5000 is kept, the same 16 cycles for it would let me compare the same place with the surface path on (optional, second).

**Report back:** the printouts, the files' sizes, and whether the rerun's first 16 cycles reproduce the flip count of the original 5000-5016 (the first two sub-windows: 1141, 1003).

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

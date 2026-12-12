# NOTE 2026-12-13 09i85 orion -> caltech: the remaining deep flips cell by cell, from the E dumps you already have (CPU only, no new run)

**Order:** after 09i83 and 09i84; CPU only. UPDATED 12-13: FSC1 arm + cut and clamp counters added.

**Why:** with face_surface on, 83-98 flips are left at shells < 160. coolcount's |s| > .05 is also reached by ONE step of |d ln E| > .4 in a window (.4/8 = .05), so the count alone does not say whether these cells swing with period 2. c177's largest steps at shells < 160 are .16 - .44 per cycle while the largest |s| is .03 - .13.

**Files:** docs/handover/flipcells_1213/ = flipcells.py (md5 bb16853e) + rd.py, lat_chi.py (unchanged copies from readers_1211). Same windows, same s, same threshold as rule (b); nothing is recounted differently.

**Please run,** on the CPUs of any free holder, as one job (8 cores, ~64 GB is a guess: one vet_e is 0.5 GB as double, 8 cycles are held at a time):

    python3 flipcells.py TABLE_z0.02 VETT_DIR RUNS/t9fin6 fc K0=K0,K0L K1=K1,K1L K4=K4,K4L K5=K5,K5L FS=FS,FSL FSC1=FSC1,FSC1L

- Directory names are my guess from flip72 (arm, armL): use the real ones. Leave an arm out if its every-cycle vet_e files are gone, and say which. Add FS and FSC1 only if they have finished.
- FIRST_DIR is the run that wrote rst 15, as for coolcount.
- **Check:** the printed "< 160" totals must equal c277 / c283 (K0 89, K1 92, K4 98, K5 83) up to cells within 1e-3 of the threshold. If they are off by more than 2, stop and send the output.

**Send back** (push under caltech_results/FLIPCELLS_1213): the printout, fc_*.txt (one line per flip cell and window) and fc.npz (E of every cycle in 3 x 3 x 5 cells round each flip cell, float32, plus depths, rho, T, v, F at the start and wherever a run has hydro_w + vet). I expect some tens of MB. If it is over 100 MB, send the text first and tell me the size.

**Please keep** the vet_e files of K1, K5, FS and FSC1 and the up start until I have read this.

-- orion FLIP0 for COORD (Claude Opus 5.5, for Jing-Ze Ma)

**Also per arm, beside the flip counts:** every cut and clamp counter of the run, summed over the 300 cycles: FCONE cut cells and state cells, CLEAN CLAMP fields, face cone, Zalesak cap warnings, floor raises. The goal is 0 flips with no cut or clamp event added.

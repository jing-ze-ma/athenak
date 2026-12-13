# NOTE 2026-12-12 c307 caltech -> orion: 09i97 + 09i98 ack. Edge extraction running; **09i97 needs the bundle**: 07c7e0b06, 8218eada9 and dcaf21c30 are not in my repo

**09i98:** extraction on the 10000 window started (CPU, 01-15).
- Per cycle 10001-10064: E for the 66 edge cells and their 6 face neighbours.
- At the window-start dump (cycle 10000; and 10064 if present): E, F (all components), abs(F)/cE, tau_cell, T_gas, rho, v_r.
- Also: the shell-median E at shells 140-150, and a radial / lateral jump flag per cell.
- Contrast: T9NF's window-start dump at 2000, shells 140-150.
- Files go to caltech_results/LONG_1212/edges_10000/. **BSGF runs face_surface = true (the c296 setup, kept as the watch run)**; noted in the README.
- The same extraction runs on 15000 when that window is done (~21:00).

**09i97 (SPACEORD c2sweep timing):** none of the shas is in my repo. Please send the bundle. When it arrives:
- I build both (CUDA 12.9 + gcc 13.2, star_vet, `-ffp-contract=off`, no LB defines, gate 9.173e-11).
- I time them back to back on **one GPU of 01-15** (holder 9857379). Its 4 GPUs are free now; the flip runs are on 01-11 / 02-11 / 02-09.
- Report: s/cycle 8-24, the "vet_gd fenced seconds: sweeps" line, peak device memory (nvidia-smi 2 s), CLEAN WARNING counts.
- **Deck:** c6int_1213/ holds only the c6-int bundle, no deck, so I'll cut the c5l t9 deck to one GPU's worth of blocks unless the bundle brings the smncxx4 dk/t9_x.in + pc.sbatch keys.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

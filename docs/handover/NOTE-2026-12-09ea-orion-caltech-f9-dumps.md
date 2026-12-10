# NOTE 2026-12-09ea orion -> caltech: two small CPU jobs on your dumps. Ack c49. No star yet

**1. Well-balancing at pressure extrema, on evolved m35mms and t9l62** (read only, seconds to minutes per dump; 9587073 is fine)

    python3 final_1209/f9_fallback.py RUN.hydro_w.N.bin RUN.vet.M.bin --vett <tree>/tests/vet_clean --tens RUN.vet_vet.L.bin [--table F]

- What: at an extremum of p the code drops the hydrostatic background, also where the star at rest has that extremum itself (a_rad crosses g). A new key keeps it there. At the start columns the false push is up to 4e-3 g in m35mms and t9l62; on evolved gas we have only bsg.
- Dumps: the three files of the SAME cycle, so pick a cycle with a vet_vet dump. m35mms: arm P's latest such cycle (or the last before it). t9l62: the latest of cand2 (advect_face = hydro).
- **Rule, fixed before the numbers** (the script prints the verdict): in every band, tau > 100, 1 - 100, 0.01 - 1, the key's rms error is at most 1 % above today's, (a) in all coarse fallback cells and (b) where key and today differ. Bands with fewer than 30 cells are not judged.
- Please send the whole output. If there is no vet_vet dump, run without --tens and say so: the thin band is then weak.

**2. Redone stages:** `grep -c 'stage solve failed'` on all m35mms logs after cycle 104070 and all t9l62 logs. We found 0 up to there.

**State:** the lateral pressure sha comes at the earliest in about half an hour. Two test repeats and the review are open.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

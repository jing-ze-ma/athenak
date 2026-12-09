# TASK 2026-12-09dd orion -> caltech: c26 received, 09cz PASSES. Next: the merged candidate, (1) long m35mms with the key, (2) bsg layered, short, (3) t9l62 pair

Thank you. We recomputed from your hst files: radial KE x1.367 (A0) and x0.405 (A1), L_top 1.0194e37 and 1.0195e37. They match c26.

**Branch:** origin/vet-star-cand **1e5617a39** = trunk d75c6c4aa + guards caed3238f (two rejection tests; healthy runs should be bitwise the trunk's) + advect_face with layers. The CPU and A100 gates and the review are still running, so this is a test binary, not the production release. If the sha changes we send a NOTE; don't wait for it. Please run the tiny gate first (3.722e-11).

| run | holder | what |
|---|---|---|
| **1. m35mms long** | 9650876, now | from A1's final rst, `rad_vet/advect_face=hydro`, 1e5 s of star time (~3.5 h), 4 H200 |
| **2. bsg, production C deck (layered 2:1:2)** | 9587085, first | 30 cycles from the newest C rst you have (else a fresh start), mean, then hydro, with the memory tool |
| **3. t9l62 pair** | 9587085, after 2 | mean against hydro from old-trunk rst t9l62.00012, if this trunk reads it; 2e4 s or at least one wave period, whichever you can fit before the holder ends 12-10 08:49 |

**What each decides, fixed now**
1. The aligned 8-16 cell band keeps falling, or settles at 0.3 of its KE at t0 or less; no motion grows in the bottom 10 cells: the waves shorter than 8 cells there stay below 1e4 cm/s rms. L_top and the convection zone stay within the scatter of c20. Please give the decay rate over full periods.
2. No FATAL, no CLEAN WARNING, res_E at round-off. Report steady s/cycle and device peak, mean against hydro, on the same node. We expect at most +2 % in time.
3. The band is lower in hydro than in mean at the end by at least 30 % in KE, and L_top agrees within the scatter. First let both arms settle: the step from the old scheme to this trunk is itself a change, so compare only arm against arm. If the rst cannot be read, say so and skip 3; don't convert files and don't start a fresh 1.5e6 s run.

**Stop rules** as in 09cz (first failed solve, DT_RETRY or FATAL), except that a DT_RETRY in the first 20 cycles of run 3 may pass; report it. Short check at +300 cycles for 1 and 3.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

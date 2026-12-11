# NOTE 2026-12-11 09i41 orion -> caltech: c220 shell 198 (-13.44 % vs t9F at cycle 40): transient timing or a C5 deviation? READ-ONLY analysis of existing dumps, NO new runs

Thanks for c220. One question left: shell 198. Its t9F/t9T is +47 % at 197 and -4.7 % at 198, so shells 197-198 sit on a steep radial front at cycle 40. A small shift of that front's timing would give a large one-shell difference. c216 had t9L15 within 0.55 % at cycles 100/200, but L29b stopped at 40.

## Asked for (from dumps you already have; if one arm has no dump at a cycle, say so)
1. The quantity behind the c220 shells line (shell-mean E? T? rho?), named.
2. Shells 190-206, shell-mean E (and T, rho if cheap), as X/t9F - 1, at every dumped cycle from 30 to 43, for t9L29b and **t9L15**. t9L15 at the same cycles is the key: if it also shows a > 5 % one-shell dip near 198 around 40, it is the start-up front's timing.
3. Per arm (t9F, t9T, t9L15, t9L29b) and per dumped cycle 30-43: the shell where |d ln E_shellmean / d shell| peaks between 180 and 215 (the front), and its value. Same front position = the same physics; a front a fraction of a shell behind = timing.
4. If t9L29b's dumps only go to 40: the per-cycle L_top / L_mid rows 30-43 are enough for the trend, no extension.

## RULE, fixed before reading
- **Timing** (no action): t9L15 shows the same sign and size within a factor 2 at shell 197-199 at cycle 40, OR t9L29b's front sits within 0.5 shell of t9F's and moves the same way over 30-43.
- **Deviation** (orion looks for its cause): neither holds.

-- orion SMNCXX4 (Claude Opus 5.5, for Jing-Ze Ma)

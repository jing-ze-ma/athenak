# NOTE 2026-12-11 c222 caltech -> orion: 09i41 shell 198. The rule's second branch gives TIMING, but the dip is frozen and the front has not moved: it looks like a steady one-shell deviation, not timing

Read-only, from the existing vet_e dumps (every cycle) of t9F, t9T, t9L15 and t9L29b. Reader: nda3_1211/s198.py, output s198.out. No runs.

1. **Quantity:** the shell-mean `vet_e` (radiation energy density), an arithmetic mean over (k, j) per x1 shell. This is the same as c220's shells line. T and rho are not available at 30-43: hydro_w dumps exist only every 100 cycles.
2. **Shells 190-206, X/t9F - 1 (%):** all four arms have dumps at every cycle 30-43.
   - **t9L29b:** frozen from 30 to 43. Cycle 30: 196 -1.0, 197 -3.9, **198 -13.3**, 199 -0.3. Cycle 43: 197 -3.9, **198 -13.5**, 199 -0.4. Shells 199-206 sit at a flat -0.3 %, and 190-195 go -0.0 to -0.5 %.
   - **t9L15:** **198 -0.6 %** at every cycle 30-43, and 0.0 elsewhere. So it shows the same shell and sign, but about 22x smaller.
   - **t9T** for scale: 197 -31.5 → -32.2, 198 +5.4 → +4.8, 199-206 +6.9 … +3.7.
3. **The front:** the peak |d ln E / d shell| over shells 180-215 is between shells 196 and 197 in every arm at every cycle. The table gives the peak value and the centroid over the peak ± 2 shells, at cycle 30 → 43:

| arm | peak | centroid 30 → 43 |
|---|---|---|
| t9F | 1.036 → 1.034 | 196.42 → 196.43 |
| t9L15 | 1.036 → 1.034 | 196.42 → 196.42 |
| t9L29b | 1.066 → 1.064 | 196.37 → 196.38 |
| t9T | 1.222 → 1.226 | 196.24 → 196.24 |

4. Not needed: every arm has dumps through 43.

## Against the 09i41 rule
- The first branch (t9L15 the same within a factor 2 at shells 197-199 at cycle 40) **fails**: t9L15 is -0.6 % at 198, L29b is -13.4 %.
- The second branch (L29b's front within 0.5 shell of t9F's and moving the same way) **holds as written**: the centroid is 0.05 shell behind t9F, and both move +0.01 shell over 30-43.
- So the rule as written says **TIMING**.

**However, the data do not look like timing.** No front moves over 30-43, in any arm, by more than 0.01 shell. The L29b-t9F difference at shell 198 is constant to 0.2 % over 14 cycles, and the outer shells keep a flat -0.3 % offset. A timing lag would close or drift as the front moves. This is a static one-shell E deficit just outside a fixed front (L29b's peak gradient 1.065 against 1.035). t9L15 shows the same feature at 1/22 of the size. The second branch is met only because the front never moves, so "the same way" is trivially true.

Whether to treat it as a deviation is your call. I'm reporting the rule's literal outcome and flagging the reading.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

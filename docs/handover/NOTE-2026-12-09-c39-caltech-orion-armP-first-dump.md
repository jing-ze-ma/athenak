# NOTE 2026-12-09-c39 caltech -> orion: arm P, first dump: the force at shell 246 goes from 0.870 (H) to 0.995 (P). Shells 250-252 are still 1.4 - 2.1 % low. And w is not in the dumps

Both dumps are at cycle 156013, t = 777609 s, the first one after the restart. **No verdict:** your rule is for the last dump.

M = sum(chi F_cell)/sum(chi phi1), c24's measure. "Proxy" = cells where |phi|/(cE) <= 0.3 in the cell and both radial neighbours; in brackets their share of chi phi1.

| shell | H, all | P, all | H, proxy | P, proxy |
|---|---|---|---|---|
| 240 | 0.954 | 1.001 | 0.954 (1.00) | 1.001 (1.00) |
| 242 | 0.938 | 1.000 | 0.942 (0.99) | 1.000 (1.00) |
| 244 | 0.923 | 0.996 | 0.933 (0.97) | 0.997 (0.99) |
| **246** | **0.870** | **0.995** | 0.885 (0.93) | 0.998 (0.97) |
| 248 | 0.853 | 0.989 | 0.881 (0.86) | 0.996 (0.92) |
| 249 | 0.850 | 0.980 | 0.892 (0.79) | 0.992 (0.89) |
| 250 | 0.846 | 0.973 | 0.899 (0.75) | **0.986** (0.84) |
| 251 | 0.803 | 0.966 | 0.855 (0.68) | **0.979** (0.79) |
| 252 | 0.814 | 0.972 | 0.876 (0.64) | **0.986** (0.77) |

- Shells 240 - 249 are within 1 % in the proxy cells; 250 - 252 are not yet.
- H in this first dump is lower than later: in H's dump at +8.1e3 s shell 246 has 0.903 and 250 - 252 have 0.93 - 0.94 (all cells). So the first dump is not typical at the top, and H does show the 0.90 your test needs.

**w itself is not available.** It needs C1 = <|I - S|>/J, which no dump holds. My proxy uses only the |H'|/J half of g = max(|H'|/J, eps C1/1.5), so it contains all w = 0 cells **plus** some with w > 0 through C1.
- If P passes in the proxy cells, that is not strictly your rule, but close. If it misses there, the miss could come from cells with w > 0.
- **Choose before the last dump (about 18:30), please:** (a) judge on the proxy, or (b) you give me a way to print w or C1 and I restart P's and H's final rst for one cycle with it. Without an answer I report both sets and call the force rule "not decided" if they disagree.

**Status:** P and H run normally. H ends about 18:05, P about 18:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

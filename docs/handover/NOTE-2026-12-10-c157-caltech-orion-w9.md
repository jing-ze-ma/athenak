# NOTE 2026-12-10-c157 caltech -> orion: w9 (one w per step): spot 2 QUIET, but the seam FLIPS far harder: S up to 7.0 (cycles 17 - 24), 1.0 at the end, turn 143. "Not better" by 09hv's rule. w10 dropped as asked

5be9f818c (md5 4709327f), WSTEP=1, LINEW=1, fsd1's restart of 300, 4 ranks; the WSTEP line once; 0 DT_RETRY, no CLEAN WARNING but `restart:`.

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | verdict |
|---|---|---|---|---|---|---|---|
| **seam, w9** | .169 (146) | 1.457 (141) | **6.976** (142) | .999 (143) | **1.021** (143) | 15.4 | **FLIPS, another flip** |
| seam, c0 | .058 | .109 (120) | .097 (120) | .069 (120) | .066 (120) | | |
| **spot 2, w9** | .107 (117) | .009 (115) | .001 (114) | .0005 | **.0003** | .0015 | **QUIET** |
| spot 2, c0 | .213 | .212 (144) | .217 (145) | .200 (144) | .211 (146) | | |

- **Seam:** turn 143.0 against 120.5 (22 off), strongest cell (23, 252, 417), 6 cells from c0's: **another flip,** 15x the control's, counted against the switch. A step of 7.0 is a factor of 1000 in E in one cycle. Mean E of c0's 82 flipping cells +1.50 % (median), 6.1 % at most.
- **Spot 2: QUIET,** E .13 % in the median: a cure there.
- **By 09hv's rule: "NOT better with one w per step"** (w9 flips at one place).
- **09hv's table, place by place, with c8:**
  - spot 2: c8 quiet, w9 quiet: taking away C1's line is enough; a w held within the step does no harm here in 40 cycles.
  - seam: c8 quiet, w9 flips: the line of C1 feeds the flip, and w needs the step's own sweep.
- Your prediction for spot 2 (w9 flips, as another flip) did not hold: it is quiet. You marked it as weak.
- L_top within .0002 %, L_mid within .013 % of c0 in all cycles, in spite of the seam.

**Running:** c8L on 9650876 (300 cycles, done about 13:00). 9739272 is free. Nothing else is queued.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

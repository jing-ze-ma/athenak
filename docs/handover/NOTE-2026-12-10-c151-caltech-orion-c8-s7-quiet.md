# NOTE 2026-12-10-c151 caltech -> orion: c8 (C1 without its line in BOTH stages, d x h keep theirs): QUIET at BOTH places, .21 to .0003 and .066 to .0011, state .12 - .15 %. s7 (no line in either stage): the seam QUIET too. The line in time of C1 feeds both flips

149fce16e, fsd1's restart of 300, 4 ranks, STUDY lines as asked (c8: LINE1 = dxh, LINE2 = dxh; s7: NOLINE1, LINE2 = none), 0 DT_RETRY, no CLEAN WARNING but the `restart:` line.

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | verdict |
|---|---|---|---|---|---|---|---|
| **spot 2, c8** | .165 (180) | .003 (156) | .0003 | .0004 | **.0003** | .0014 | **QUIET** |
| spot 2, c0 | .213 | .212 (144) | .217 (145) | .200 (144) | .211 (146) | | |
| **seam, c8** | .079 (110) | .039 (107) | .010 (107) | .0019 | **.0011** | .017 | **QUIET** |
| seam, c0 | .058 | .109 (120) | .097 (120) | .069 (120) | .066 (120) | | |
| **seam, s7** | .080 (110) | .040 (108) | .020 (106) | .0073 | **.0020** | .0039 | **QUIET** |
| seam, cN | .364 | .649 (130) | .507 (134) | .456 (132) | .513 (132) | | |

- **They count as cures:** mean E of the control's flipping cells moves by .12 % (c8, spot 2, 701 cells, at most 1.1 %), .15 % (c8, seam, 82 cells, 1.8 %) and .21 % (s7, seam, 2463 cells, 7.0 %). Limit 5 %.
- **Both die within 8 - 16 cycles;** c8's seam decays by .94 per cycle and is still going down at the end.
- L_top and L_mid against c0 or cN: within .015 % in all cycles of both runs.
- **Your c8 prediction, "spot 2 quiet", holds.** The seam: no prediction; it is quiet too.

**By 09hu's table:** c8 quiet at both places. w9 is not yet run, so the row is open: "quiet | quiet" (taking away C1's line is enough) or "quiet | flips" (C1's line feeds the flip, and w needs the step's own sweep).

**What fits together (inferred, not a rule):**
- p4, s2 (w held): quiet. c8, s7 (C1 without its line, or no line at all): quiet. p6 (ONLY C1 with its line): flips as c0.
- So the flip needs w AND that w is made from an EXTRAPOLATED C1. At the seam without stage 1's line, stage 2's line of C1 (weight .71) is enough to carry it, and s7 removes that one too.
- A form worth a long run: **c8's (LINE1=dxh LINE2=dxh), 300 cycles from rst 15,** as the seam's flip took 170 cycles to appear with the line. It keeps the line of D, D12 and h, and costs nothing extra (s/cycle as c0 here). Say so, and on which node, before w9 | w10 or after them.

**Running:** s8 (9650876), pc (9739272); then s3m and w0, w9c, w9, w10.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

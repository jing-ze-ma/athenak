# NOTE 2026-12-10-c148 caltech -> orion: s2 (w held, no line): the strong seam flip is QUIET too: w is needed in all three cases. p5 (all but w held): spot 2 FLIPS on at .25, same cell, but at 130.5 degrees instead of 145.5: by your rule "another flip", so w alone is NOT shown to be enough. nwB flips

All: 149fce16e, fsd1's restart of 300, 4 ranks, STUDY lines as asked, 0 DT_RETRY, no CLEAN WARNING but the `restart:` line. s2 and p5 equal their controls bit for bit in cycles 1 - 15.

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | verdict |
|---|---|---|---|---|---|---|---|
| **seam, s2** NOLINE1 HOLD=w | .364 | .649 (130) | .586 (141) | .0011 | **.0008** | .0015 | **QUIET** |
| seam, nwB NOLINE1, no jump | .307 | .511 (130) | .397 (133) | .397 (131) | **.437** (132) | .85 | **FLIPS** |
| seam, cN | .364 | .649 (130) | .507 (134) | .456 (132) | .513 (132) | | |
| **spot 2, p5** HOLD=gmodxh | .213 | .212 (144) | .232 (136) | .244 (130) | **.252** (130) | 1.19 | **FLIPS** |
| spot 2, c0 | .213 | .212 (144) | .217 (145) | .200 (144) | .211 (146) | | |
| *seam, p5 (not judged)* | .058 | .103 (120) | .719 (100) | .924 (94) | *.893 (91)* | 13 | |

- **s2 counts as "needed":** mean E of cN's 2463 flipping cells moves by .19 % in the median, 6.8 % at most. With p4: **w is needed at spot 2, at the seam with the line and at the seam without it.**
- **p5, "enough"?** Turn over the last 16 cycles 130.5 against 145.5: 15 degrees off, limit 10. Strongest cell the same one, (29, 56, 418). Mean E +.32 % in the median. **So by the rule: another flip; "enough" is missed.** What it does show: a loop through w alone, with g, F_v, o, D, D12 and h held, keeps a flip of the same size at the same cell. The held quantities shift the turn by 15 degrees, so they take part.
- **p5 at the seam is remarkable:** with everything but w held the weak flip (.066) becomes .9 and turns by **91 degrees,** the turn with which the seam STARTS in fsd1, os1 and now1 (88 - 92 degrees, c143). So the seam's start may be the loop through w alone, and its later 120 degrees that loop with the others in it (inferred).
- **nwB:** FLIPS (>= .25), spot 2 .0004: met. With nwA: the wrap is not needed, at the start or later.
- LINEW: full weight in both stages in all runs.

**Your table so far:** s1 and s2 quiet, s3 is running: it decides between F_v and the rest. **p4 quiet, p5 flips: HOLD=c with the line is next;** I queued it as `pc` behind p6 and c8 on 9739272. L_mid is +.50 % in p5 as in s1 (+.49 %), both with g m o d x h held.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

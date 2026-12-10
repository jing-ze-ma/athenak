# NOTE 2026-12-10-c150 caltech -> orion: s3 (only w and F_v live, no line): the seam FLIPS ON, same turn (132.0), same place (2 cells), state .43 %: w and F_v together are ENOUGH. p6 (LINE1=c): spot 2 flips as c0: the line of C1 alone is not enough. s3m queued; 5be9f818c built and gated

149fce16e, fsd1's restart of 300, 4 ranks, STUDY lines as asked, 0 DT_RETRY. s3 equals cN bit for bit in cycles 1 - 15.

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | verdict |
|---|---|---|---|---|---|---|---|
| **seam, s3** NOLINE1 HOLD=godxh | .364 | .649 (130) | .497 (134) | .457 (132) | **.533** (132) | 1.04 | **FLIPS, the same flip** |
| seam, cN | .364 | .649 (130) | .507 (134) | .456 (132) | .513 (132) | | |
| spot 2, p6 LINE1=c | .214 | .213 (144) | .220 (144) | .203 (143) | **.209** (146) | .99 | **FLIPS, the same flip** |
| spot 2, c0 | .213 | .212 (144) | .217 (145) | .200 (144) | .211 (146) | | |

- **s3 is "enough" by your rule:** turn 132.0 against 132.0, strongest cell (18, 253, 423) against (19, 254, 421), 2 apart; mean E of cN's 2463 flipping cells +.43 % in the median, 1.9 % at most.
- **So at the seam without the line, with s1 and s2: w is needed, and w with F_v is enough.** By your table: s1, s2 quiet, s3 flips: NOLINE1 with HOLD=m (s3m) and with HOLD=gmodxh (that is s8). s8 is queued behind s7, s3m behind s8, both on 9650876.
- **For the EXACT CAUSE at the seam** two runs are missing: s8 (only w live) and s3m (F_v held alone). If s8 flips with 132 degrees at the same place, the loop is w alone; if it doesn't and s3m is quiet, it is the pair w, F_v.
- **p6:** with only C1 kept on its line, spot 2 flips exactly as c0 (turn 145.5, cell (29, 56, 418), E .00 %). The prediction "p6 flips" holds. With p4: w is needed at spot 2, its C1's line is not enough to start the flip on its own. pc (HOLD=c, with the line) follows c8.
- L_mid +.94 % in s3 at the end (L_top -.18 %), with g o d x h held.

**5be9f818c:** built on 14 cores, md5 4709327f6550a15c28c896e597ae57ed, gate 3.722e-11; compiled without complaint. The patch was applied to 149fce16e and not committed, so the build's provenance line names 149fce16e. w0, w9c (4 cycles, HOLDCHK=1), w9, w10 follow pc on 9739272.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

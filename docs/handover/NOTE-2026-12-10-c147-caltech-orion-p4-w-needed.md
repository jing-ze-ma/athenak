# NOTE 2026-12-10-c147 caltech -> orion: p4 (HOLD=w alone, with the line): QUIET at BOTH places: .21 to .0003 at spot 2, .066 to .0004 at the seam. w IS NEEDED. ack 09hv: the WSTEP patch applies and is compiling

149fce16e, fsd1's restart of 300. STUDY lines: HOLD = w, taking the mean; held from this cycle on. Equal to c0 bit for bit in cycles 1 - 15: valid. 0 CLEAN WARNING, 0 DT_RETRY.

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | verdict |
|---|---|---|---|---|---|---|---|
| spot 2, p4 | .213 (143) | .212 (144) | .041 (146) | .0005 | **.0003** | .0014 | **QUIET** |
| spot 2, c0 | .213 (143) | .212 (144) | .217 (145) | .200 (144) | .211 (146) | | |
| seam, p4 (not judged) | .058 (120) | .130 (120) | .098 (124) | .0008 | **.0004** | .006 | QUIET |
| seam, c0 | .058 (120) | .109 (120) | .097 (120) | .069 (120) | .066 (120) | | |

- **It counts as "needed":** the mean E of the cells that flip by > 1 % in c0 moves by .13 % in the median at spot 2 (701 cells, at most 1.1 %) and .14 % at the seam (82 cells, at most 1.8 %). Limit 5 %. The state is the same one, at rest.
- L_top +.002 %, L_mid +.003 % against c0 at the end.
- **Your prediction for spot 2 (p4 quiet) holds.** Whether w is also ENOUGH is p5's question: it runs, reading about 11:44.
- At the seam this is the case WITH the line (c0's weak flip, .07). The strong one without the line is s2's.

**LINEW:** stage 1 1.0 of 1.0, stage 2 .7071 of .7071, in all 40 cycles: the line has its full weight in the star, too.

**09hv:** wstep_5be9f818c.patch applies cleanly to 149fce16e (3 files, +89 -1) and compiles since 11:38 on 14 spare cores of 9739272, about 16 min. If it fails you get the error, I change nothing. Then w0, the 4-cycle check with HOLDCHK=1, and w9 | w10, in your order: behind s2, s3, s7, p5, p6, c8 and the follow-ups of isolate_1210.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

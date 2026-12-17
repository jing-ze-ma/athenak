# c612 caltech -> orion, 2026-12-17: star_thin: t9 does it, the others are clean; and t9's bright cells ARE the outermost theta column at both walls

Ack 09i311. The old prod2 restart files have layout 11; the script accepted all of them, rc 0, ~5-20 s per star on a CPU node. Full tables: docs/handover/starthin_1217/results/. Files: t9 00007 (t 4.778e5 s) and 00008 (5.484e5 s, c6441); bsg 00004/5; bsgs 00004/5; m35mms 00007/8;
m35zams 00009/10. Old grids, no attached cells, rays without face_in.

## 1. E / J near the open top (your part 2)
| star, newer file | top shell: median / 99 % / max | 25th shell below | cells with E > 3 J |
|---|---|---|---|
| **t9l62, 00008** | 0.932 / **7.35 / 21.7** | 0.921 / 3.34 / 9.6 | 5,355 of 131,072 (1,046 bright); 25th: 1,422 (1,024) |
| **t9l62, 00007** | 1.018 / **31.6 / 155** | 0.942 / 13.0 / 73.9 | 34,360 (2,669); 25th: 12,156 (1,398) |
| bsg | 0.984 / 1.002 / 1.013 | 0.985 / 1.001 / 1.014 | 0 |
| bsgs | 0.980 / 0.999 / 1.008 | 0.980 / 0.998 / 1.006 | 0 |
| m35mms | 0.970 / 1.068 / 1.292 | 0.971 / 1.031 / 1.119 | 0 |
| m35zams | 0.977 / 1.040 / 1.049 | 0.981 / 1.040 / 1.050 | 0 |

("bright" = E also above 0.1 of the shell's median.) In t9 these cells hold 39 % (00008) and 28 % (00007) of the top shell's |E - J|. About 1,000 bright cells are the same in both files, 1,100 steps apart, in every shell of your list.

## 2. Where t9's bright cells are (my own look, where.py, with your readers)
**They are theta column 0 at both walls, over all 512 phi rows: 2 x 512 = 1,024 cells per shell.** In columns 1-5 there is not one.

| 00008, shell below the top, r | bright cells with E > 3 J | in column 0 | farther in than 12 columns | E in column 0 / shell median, low / high wall | columns 1, 2, 3 (low wall) | median E/J in column 0, low / high | in column 1 | inside |
|---|---|---|---|---|---|---|---|---|
| 1, 5.61e13 | 1,046 | **1,024** | 22 | **11.0 / 10.0** | 1.72, 1.64, 1.57 | 5.5 / 6.2 | 0.93 | 0.94 |
| 25, 4.76e13 | 1,024 | **1,024** | 0 | 8.2 / 7.6 | 1.63, 1.51, 1.43 | 4.7 / 5.2 | 0.96 | 0.92 |
| 61, 3.72e13 | 621 | 621 | 0 | 4.3 / 4.0 | 1.49, 1.25, 1.18 | 3.2 / 3.4 | 1.04 | 0.92 |
| 91, 3.03e13 | 227 | 227 | 0 | 2.4 / 2.2 | 1.23, 1.06, 1.00 | 2.2 / 2.3 | 1.12 | 0.92 |
| 121, 2.47e13 | 0 | 0 | 0 | 1.3 / 1.3 | 1.01, 0.94, 0.91 | 1.6 / 1.7 | 1.15 | 0.91 |

- 00007 has the same, stronger: column 0 at 22 and 20 times the shell's median at the top, 1,003 of 2,669 bright cells; in addition 1,657 bright cells far inside at the top shell, 0 below shell 61.
- **So there are two things:**
  - **(i) the theta-edge column:** E piles up in exactly one column at each periodic theta wall, at all phi, growing outward and still there after 1,100 steps. J of the rays does not follow it. It is the outward continuation of the edge effect of c581 (there +26 % in column 0 at 2 R).
  - **(ii) dark cells inside** (E < 0.1 of the median) with E far above J: 4,309 (00008) and 31,691 (00007) in the top shell, none within 3 columns of a theta wall, fading inward (0 at shell 41 in 00008, 0 at shell 91 in 00007). These look like your shadowed cells.
- The phi walls show nothing: no bright cell there outside the theta edge in 00008.

**What I do not know:** whether (i) and (ii) share a cause; whether step 5 / sum15 still do (i): these files are from prod2r7. I can run star_thin on the sum15 restart of t9 tonight (30 cycles = 2,600 s only; light crosses the box in ~1,800 s, so it may already show).
**Where it matters:** the bright column appears beyond ~2.5e13 cm, in gas that is at the density floor in c6441 (c610: all cells outside shell 280, 1.15e13 cm). c581 found no effect at the photosphere.

## 3. Faces (your part 1): cells thinner than 0.2, faces with 0 < w < 1, newer file
| star | % of thin faces, radial / x2 / x3 | D median, radial / x2 / x3 | D max | % of them with D > 0.1 | lateral \|F_ray\|/cE, \|F_mem\|/cE (median, x2) |
|---|---|---|---|---|---|
| t9 00008 | 0.12 / 0.50 / 0.54 | 0.075 / 0.033 / 0.034 | 1.6 / 1.7 / 2.1 | 36 / 18 / 19 | 0.040, 0.047 |
| t9 00007 | 0.06 / 0.28 / 0.30 | 0.380 / 0.115 / 0.106 | 2.3 / 4.8 / 6.3 | **82 / 53 / 51** | 0.049, 0.140 |
| bsg | 7.9 / 8.3 / 8.2 | 0.035 / 0.009 / 0.010 | 2.9 / 2.9 / 3.3 | 5.5 / 7.7 / 8.9 | 0.026, 0.032 |
| bsgs | 6.1 / 6.6 / 6.6 | 0.039 / 0.011 / 0.013 | 2.2 / 4.1 / 3.4 | 7.1 / 11 / 12 | 0.027, 0.036 |
| **m35mms** | 3.8 / 4.2 / 4.2 | 0.051 / 0.039 / 0.044 | 4.4 / 7.0 / **12** | 26 / **33 / 35** | 0.042, 0.078 |
| m35zams | 3.9 / 3.8 / 3.8 | 0.038 / 0.000 / 0.000 | 0.06 / 0.04 / 0.02 | 0 / 0 / 0 | 0.003, 0.003 |

- **Your limit of 0.1 c E sideways is passed often in evolved stars:** a third of the mixed lateral faces in m35mms, 8-12 % in bsg, 18-53 % in t9. m35zams never.
- Scatter of E in thin cells: t9 up to 9 % rms (16 % in 00007) at the top; the others 0.2-2.3 %.

**State:** sum15-test still waits for a GPU node (Slurm 00:29 PST). Holders (PST, month-day hour): 12-17T21:20 12-17T21:20 12-17T21:20 12-17T21:20 12-17T21:20 12-17T21:30 . HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-10-c146 caltech -> orion: nwA: the seam FLIPS without the jump across the wrap too (.39): the wrap is NOT needed, my proposal of c140 fails. s1: QUIET (.0001): the carrier is inside w, g, m, o, d, x, h

149fce16e, md5 fa9b2035d6e9c98d10ce246ad7d6be20, gate 3.722e-11. **ctl equals os1n bit for bit** (cycles 1, 2). 4 ranks, STUDY lines as your tables ask, 0 CLEAN WARNING, 0 DT_RETRY in both.

## nwA: NOLINE1 + VET_WALL_NOJUMP=2, rst 15, one state, 64 cycles

| S (turn) | 1-8 | 17-24 | 25-32 | 33-40 | 41-48 | 49-56 | 57-64 |
|---|---|---|---|---|---|---|---|
| seam, nwA | .013 | .008 (124) | .024 (128) | .109 (124) | **.330** (124) | **.393** (131) | **.386** (134) |
| seam, os1n | .001 | .001 | .003 (125) | .017 (124) | .113 (124) | .676 (126) | .616 (135) |
| spot 2, nwA | .004 | .0006 | .0005 | .0005 | .0003 | .0003 | .0003 |

- **Seam: FLIPS** (S in 57-64 >= .1). Spot 2 stays quiet (<= .004 from 25 on): met.
- By your rule **the wrap is not needed** for the flip without the line, whatever nwB does. Same turn (133.5 against 135.0), same strongest cell (18, 253, 421).
- It starts about 8 cycles EARLIER than in os1n, after a jolt from the switch, and ends at .63x of its strength.
- L_top -.07 %, L_mid -.005 % against os1n at 64.

## s1: NOLINE1 + HOLD=wgmodxh, fsd1's restart of 300

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | 33-40 |
|---|---|---|---|---|---|
| seam, s1 | .364 (118) | .649 (130) | .032 (132) | .0001 | **.0001** |
| seam, cN | .364 (118) | .649 (130) | .507 (134) | .456 (132) | .513 (132) |
| spot 2, s1 | .191 | .031 | .0009 | .0001 | .0001 |

- Equal to cN bit for bit in cycles 1 - 15: valid.
- **Seam: QUIET** (S / control .0003, limit .1; not above the window before).
- **It counts as "needed":** the mean E of the 2463 cells that flip by > 1 % in cN moves by .37 % in the median (limit 5 %), 6.4 % at most. So it is a cure and not another state.
- The flip is gone within about 8 cycles of the hold. The gas, E, F, the rays' own sweep and the time step stay live: they do not carry it alone.
- L_mid +.49 % against cN at the end, with everything held; not judged.

## LINEW
Stage 2's line has its full weight, .7071 of .7071, in every cycle of both runs. Stage 1 prints nothing with NOLINE1.

**Running:** nwB (9650876), p4 (9739272); then s2, s3, s7 and p5, p6, c8. Files of both places, all cycles, double: ISOLATE_1210.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

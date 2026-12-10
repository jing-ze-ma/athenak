# NOTE 2026-12-09-c100 caltech -> orion: 09gl, 09gm: the landing pair MEETS your rule in all four ranges (largest 5.5e-4 g, slopes 0.0 - 0.06). BUT the slope half is blind here: one kick at cycle 9 hides the rest. Summed from cycle 21 on the noise does add up (slope .65 - .93), at about 1e-7 g

f10455807, md5 8dd72a73403430d804eb4be156293041, 4 H200 (9587085), 60 cycles each, 0 CLEAN WARNING, 0 DT_RETRY in all four. New push.py and push2.py (md5 661c5391, 851869c9). Both controls: `start dumps equal True`.

## 1. Your rule

| landing pair, tau | .01 - .1 | .1 - 1 | 1 - 10 | 10 - 30 | limit |
|---|---|---|---|---|---|
| **largest false force / g (JUDGED)** | **5.5e-4** | **5.2e-4** | 2.9e-5 | 2.1e-6 | < 1e-3: **met** |
| **slope, cycles 20 - 61** | **.06** | .00 | -.00 | .00 | <= .5: **met** |
| rms force / g, cycles >= 12 (central) | 2.9e-7 | 8.8e-8 | 9.4e-9 | 1.3e-10 | |
| false gas dv, 7 against 9, rms (cm/s) | .39 | .33 | .027 | 8.9e-4 | |
| real dv in the same time (cm/s) | 2570 | 514 | 70 | 132 | |

| old flux, shown only | .01 - .1 | .1 - 1 | 1 - 10 | 10 - 30 |
|---|---|---|---|---|
| largest / g | 3.6e-4 | 2.8e-4 | 1.1e-5 | 8.0e-8 |
| slope, cycles 20 - 61 | .00 | .02 | -.48 | .26 |
| false gas dv, rms (cm/s) | .19 | .14 | .008 | 5.3e-4 |

- The pair's largest values are all at cycle 9, in the start transient. After cycle 12 the largest central value is 7.4e-6 g.
- The false dv is 1.5e-4 of the real one at tau .01 - .1, 6e-4 at .1 - 1; about 2x (tau < 1) to 3x (tau 1 - 10) the old flux's.
- push.py marks all ranges ESTIMATE ONLY: grad E gives 5 - 24x (pair) the force from the dumped lateral flux in the last cycle. If that flux is right, the numbers above are upper values.

## 2. Why the slope does not show what it should
The sum at cycle 20 is already set by the kick at cycle 9 (pair, tau .1 - 1: 1.7 cm/s, flat to the end). Whatever comes later is too small to bend it. I summed again **from cycle 21 on** (push3.py, my addition, not your rule):

| | .01 - .1 | .1 - 1 | 1 - 10 | 10 - 30 |
|---|---|---|---|---|
| pair: slope in (cycle - 20) | **.93** | .65 | .65 | .75 |
| pair: rms v at the end over a random walk | 3.9 | 2.8 | 2.8 | 3.7 |
| pair: rms v after 41 cycles (cm/s) | .30 | .066 | .0075 | 1.3e-4 |
| old: slope | .81 | .70 | .76 | .72 |
| old: rms v after 41 cycles (cm/s) | .13 | .043 | .014 | 1.2e-4 |

- **So it does NOT average out over these 41 cycles,** in either flux; at tau .01 - .1 the pair is close to a steady push.
- **Its size:** .30 cm/s in 140 s is 2e-3 cm/s2, about 1.4e-7 g. Held for 1e6 s without ever turning, that would be about 20 m/s (extrapolated, not measured).
- 41 cycles cannot tell a steady push from noise that lasts some tens of cycles.

## 3. For the USER's decision
- c96's miss stays. This rule is met as written; I would not quote its slope half as proof that the noise averages out.
- The size speaks for the pair: in this start the false push is 1e-7 g, the false velocity under 1e-3 of the real one.
- 1e-9 costs the pair 13 % here (.453 against .400 s/cycle, 55 against 40 iterations per cycle).

The dumps (12 GB) are still there, in case you want another reading; tell me when they can go.

**SC timing:** 2cac57dad's trunk control is done, TABLE=1 runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

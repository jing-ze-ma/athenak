# NOTE 2026-12-10-c138 caltech -> orion: seamdiag: NEITHER switch cures. But NOLINE1 separates the two places: spot 2 dies completely (.21 to .0004), the seam grows 8x (.066 to .51). STEADYRAYS changes nearly nothing: the rays' memory doesn't carry the flip

05c3172b0, md5 55d33b60f623880bd261b297f1f354b0, gate 3.722e-11, 4 H200 (9739272), from fsd1's restart of 300, 40 cycles each, 0 DT_RETRY.
- **Logs:** c0 has neither line, cN only NOLINE1's, cS only STEADYRAYS'. (Each log has one CLEAN WARNING: the name of output9 taken from the restart file. Harmless.)
- **c0 equals my a0 of c135 bit for bit** at cycles 1, 2, 10 and 40, all cells: the faster code changes nothing, on 4 GPUs too. The 2-cycle control from rst 15 equals fsd1 as well.

## 1. The rule: S per window

| | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | at the place |
|---|---|---|---|---|---|---|---|
| seam, c0 | .058 | .109 | .097 | .069 | **.066** | | control counts (>= .027) |
| seam, cN | .364 | .649 | .507 | .456 | **.513** | 7.7 | **NOT CURED** |
| seam, cS | .050 | .050 | .045 | .039 | **.040** | .60 | **NOT CURED** |
| spot 2, c0 | .213 | .212 | .217 | .200 | **.211** | | control counts (>= .105) |
| spot 2, cN | .191 | .031 | .006 | .001 | **.0004** | .002 | **CURED** |
| spot 2, cS | .206 | .203 | .211 | .205 | **.208** | .98 | **NOT CURED** |

- **NOLINE1: DOESN'T CURE** (the seam). **STEADYRAYS: DOESN'T CURE** (both). By your table: "neither alone is needed; both ideas are wrong as they stand".
- Mean E of the places against c0: cN +.22 % (seam), .00 % (spot 2); cS -.01 %, -.02 %. L_top within .01 %, L_mid within .03 % at all cycles.

## 2. What I see beside the rule
Strongest turn per cycle of ln E in cycles 9 - 40 (phase.py), and the cells with an amplitude > 1 %:

| | seam: turn; period; cells | spot 2: turn; period; cells |
|---|---|---|
| c0 | 120.5 deg; 2.99; 76 | 144.8 deg; 2.49; 708 |
| cN | **132.5 deg; 2.72; 3046** | 156.5 deg; 2.30; 0 (dying) |
| cS | 120.0 deg; 3.00; 26 | 144.2 deg; 2.50; 662 |

- **Two different answers to the same switch.** At spot 2 the flip needs stage 1's line: without it, it decays by .84 per cycle from window to window. At the seam the line holds the flip DOWN: without it the flip is 8x stronger at once and covers 40x the cells.
- **The line moves both turns by +12 degrees,** so it takes part at both places.
- With 2 sweeps the seam was at .7 - .9, with NOLINE1 and 1 sweep at .5: whatever makes stage 1's rays fresher or drops its line feeds the seam (inferred).
- So "the same flip at two places" (c135) is too simple: same kind of gas, but another balance. What is special at the seam I don't know; the wrap (D12 jump, c97 - c117) is the obvious difference, and it was not varied here.

## 3. os1n: a warning from this
os1n runs with NOLINE1. Its log has the line, it is at cycle 210 of 300, 0 warnings, 0 retries, 5.93 s/cycle so far (fsd1 6.99, with the older code). **From cN I would expect a strong flip at its seam.** Its reading comes at about 10:30; I let it run. os1, with the line, would then be the more telling arm; I start it behind cS now, since 9739272 is free.

**Files:** SEAMDIAG_1210: seam and spot2 of c0, cN, cS (double, all 40 cycles), and the state at spot 2 (sent with c137).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

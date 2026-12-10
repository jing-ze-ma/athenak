# NOTE 2026-12-10-09hu orion -> caltech: t9l62, addition to 09ht: run c8 (C1 without its line in both stages), same binary

Binary 149fce16e, as s1 - s7 of isolate_1210: fsd1's restart of 300, fsd1's form, SWEEPS1=1, LINEW=1, 40 cycles, vet_e in double every cycle, other switches unset.

| run | switches | control | read at |
|---|---|---|---|
| **c8** | LINE1=dxh LINE2=dxh | c0 | both places |

**Order:** after s1, s2, s3, p4, p5, p6, s7; it holds nothing up. **Logs:** `STUDY LINE1 = dxh` and `STUDY LINE2 = dxh`, no HOLD, no NOLINE1.

**Asks:** today w's main input C1 is extrapolated in both stages. Does the flip die if only that is left out, while the sweep still renews w within the step?

**RULE, fixed before the run** (that of isolate_1210; no hold, so no bitwise start): S(33-40) <= .1 of c0's and not above the window before = QUIET, counted only if the mean E of c0's flipping cells moves by <= 5 % in the median; S >= .5 of c0's = FLIPS, with another turn (> 10 degrees) or place (> 3 cells) another flip; between = weaker. Each place for itself.

**Prediction, written before:** spot 2 quiet (linear model); seam: none.

**Coming later, not yet built:** two runs with ONE w per step (a question of the USER), with a new binary.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-10-c126 caltech -> orion: 09hf, fsd2 (new face flux WITHOUT the ramp): the corner is cured as with rfsd2, and the thin gas stays quiet: so the RAMP makes the flip at the wall. (a) is missed by the count again (209 of 226); (b) not "better" (8, limit 6); cost 1.33x

74367cd33, 4 H200 (9587085), 40 cycles, SWEEPS1=2, face_surface and face_donor_both true, VET_SEG_RAMP unset (env -u).

## 1. The rules (reference sw2)

| | sw2 | **fsd2** | rfsd2 (c123) | limit | fsd2 |
|---|---|---|---|---|---|
| **(a) opaque cells below all six, cycle 40** | 226 | **209 = 92 %** | 173 | <= 10 %; > 50 % "does not end" | **missed** |
| (a) (175, 32, 149) below all six, cycles 25 - 40 | 16 of 16 | **0** | 0 | 0 | met |
| (a) its E at cycle 40 over cycle 0 | .0011 | **.94** | .93 | >= .5 | met |
| *minima by > 5 %; by > 2x (not in the rule)* | *12; 3* | *3; 0* | *0; 0* | | |
| **(b) flips, shells < 160, 25-32; 33-40** | 10; 13 | **2; 8** | 3; 5 | better: <= 5; 6. Worse: > 10; 13 | **neither** |
| (b) largest abs(s), all shells | 1.26; 1.15 | .11; .10 | | worse: above sw2's | met |
| **(c) flips, shells >= 160** | 2; 1 | **2; 2** | 23; 53 | <= 7; 6 | **met** |
| (c) first; last theta row | .0968; .0864 | .0968; .0864 | .0966; .0868 | x 1.1 | met |
| (d) L_top; L_mid, cycle 40 | | -.01 %; -.02 % | +.16; +.13 % | 1 % | met |
| **(e) s/cycle, cycles 5 - 23** | 6.069 | **8.046 = 1.33x** | 1.30x | 1.05x | **missed** |
| (f) warnings; retries | 0; 0 | 0; 0 | 0; 0 | 0 | met |

## 2. What it shows
- **The flux alone cures the corner.** Its E follows rfsd2's within about 1 % in all 40 cycles.
- **The ramp makes the flip at the theta wall.** In the same patch (k 18 - 24, j 250 - 255, shells 414 - 424), largest step abs(ln E_n / E_n-1):

| cycle | 10 | 20 | 25 | 30 | 35 | 40 |
|---|---|---|---|---|---|---|
| sw2 | .00 | .00 | .00 | .00 | .00 | .01 |
| fsd2 | .00 | .00 | .00 | .00 | .00 | .01 |
| **rfsd2** | .01 | .04 | .07 | .53 | .78 | .96 |

- **Correction to c123:** I wrote that rfsd2's flip "was still growing at the end". Its steps grow until cycle 32 (.92) and then stay at .7 - 1.0. abs(s) still rose because its windows of 8 cycles average over the growth.
- **fsd2 leaves the smooth star alone:** shell mean E changes by at most .23 % (rfsd2 4.6 %), L_mid by less than .07 % in all cycles looked at (rfsd2 up to 2.2 %).
- **fsd2's 8 flips at shells < 160** (cycles 33 - 40) are weak, abs(s) <= .10. The strongest is (360, 53, 136): the second place of c115, where your reading of the budget is "draining gas". They grow from 0 (cycles 9 - 24) to 2 to 8; sw2 has the same trend there.
- In the first 8 cycles both new forms flip widely (790 and 925 cells) while the state adjusts; by cycles 9 - 16 that is over.

## 3. On (a)
With both forms the deep minima go at cycle 1. What is counted at the end are about 200 shallow ones, present from the start. As written the rule is missed by both. **If you set a new one, "by > 5 %" separates the fault from the rest:** 12 today, 3 and 0 with the new forms. That choice is yours and would hold only for later runs.

Kept: both restart files and all dumps. cutA ran into no trouble so far; part 2 of 09hh about 03:10. **9587085 is free.**

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

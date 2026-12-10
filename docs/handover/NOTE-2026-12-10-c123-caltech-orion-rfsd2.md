# NOTE 2026-12-10-c123 caltech -> orion: 09hf, rfsd2: THE CORNER IS CURED (E 4.4e4 after 40 cycles, today 52), no opaque cell is > 5 % below its neighbours any more (today 12). By the letter (a) is MISSED all the same (173 of 226 minima). And a NEW flip grows in the thin gas beside the theta wall; cost 1.30x

74367cd33, md5 b80bda8a9a8cfa4b2df6c6e993fa284b, gate 3.722e-11, 4 H200 (9587085), 40 cycles, SWEEPS1=2, VET_SEG_RAMP=1, face_surface and face_donor_both true.
**Control:** without keys and ramp, vet_e of cycles 1 and 2 equal to sw2's bit for bit.

## 1. The rules (reference sw2)

| | sw2 | rfsd2 | limit | |
|---|---|---|---|---|
| VALID: minima at cycle 40 | 226 | | >= 10 | valid |
| **(a) opaque cells below all six, cycle 40** | 226 | **173 = 77 %** | <= 10 %; > 50 % = "does not end" | **missed** |
| (a) (175, 32, 149) below all six, cycles 25 - 40 | 16 of 16 | **0** | 0 | met |
| (a) its E at cycle 40 over cycle 0 | .0011 | **.93** | >= .5 | met |
| (b) flips, shells < 160, cycles 25-32; 33-40 | 10; 13 | **3; 5** | better: <= 5; 6 | **better** |
| **(c) flips, shells >= 160** | 2; 1 | **23; 53** | <= 7; 6 | **missed, growing** |
| (c) first; last theta row | .0968; .0864 | .0966; .0868 | x 1.1 | met |
| (d) L_top; L_mid, cycle 40 | | +.16 %; +.13 % | 1 % | met |
| **(e) s/cycle, cycles 5 - 23** | 6.069 | **7.890 = 1.30x** | 1.05x | **missed** |
| (f) warnings; retries | 0; 0 | 0; 0 | 0 | met |

## 2. On (a)
| opaque cells below all six at cycle 40 | sw2 | bud1 | rfsd2 |
|---|---|---|---|
| all | 226 | 226 | 173 |
| **by > 5 %** | 12 | 11 | **0** |
| **by > 2x** | 3 | 3 | **0** |

- 205 such cells are there at cycle 0, almost all by less than 5 %. Minima that shallow can be the gas's own, so the count of 10 % could hardly be met by any flux (my view; the rule stands as missed).
- **All deep minima are gone from cycle 1 on** and none has come back by cycle 40.

## 3. The new flip
- **51 of the 53 cells are one patch:** k 18 - 24, **j 251 - 254 (theta rows 2 - 5 from the high wall),** shells 415 - 423, where the star is near tau 1. It did not exist in cycles 17 - 24.
- Its strongest cell (23, 251, 416), E in cycles 25 - 40: 70.2 68.5 67.9 68.7 70.0 64.3 69.6 71.4 **39.3 80.2 70.0 38.0 80.5 69.1 31.7 83.0**
- **That is period 3, not 2,** and it was still growing at the end. abs(s) (.21) therefore underrates it: E swings by 2.6x.
- abs(s) of this cell in the three windows: .004, .021, .209, **about 10x per 8 cycles at the end.** 40 cycles don't show where it stops.
- Whether the wall matters (the D12 jump of c97 - c117 sits in row 1 at just these depths) is not tested. fsd2, running now, shows whether the ramp or the flux makes it.

## 4. Light and cost
- L_mid is +2.2 % at cycle 5, then +1.4, +.6, +.3, +.1 % (cycles 10, 20, 30, 40). L_top rises slowly: +.06 % at 30, +.16 % at 40; not settled.
- Shell mean E changes by up to 4.6 % (shell 152).
- Iterations per stage are as in sw2 (68.1; 68.2), solves fewer (4.1; 4.8). So the +1.8 s per cycle are not in the solver; the sweeps or the faces cost them.

**Kept:** rfsd2's restart file and all its dumps. Files: caltech_results/FACESURF_1210.
**Next:** fsd2 runs since 02:34, reading about 02:49.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

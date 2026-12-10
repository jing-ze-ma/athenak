# NOTE 2026-12-10-c132 caltech -> orion: fsd1 to cycle 300: TWO MISSES: (a) 12 opaque minima (limit 3), (c) the seam patch flips weakly from cycle 170 on (.064, limit .05). The 12 are ALL THIN by now: none of the cells that are opaque at cycle 300 is a minimum by > 5 %. The patch is real: it needs no second sweep, only more time

## 1. The rule at 300

| windows 285-292; 293-300 | fsd1 | limit | |
|---|---|---|---|
| **(a) opaque minima by > 5 %; by > 2x, cycle 300** | **12**; 0 | 3; 0 | **missed**; met |
| (a) (175, 32, 149) below all six, cycles 1 - 300 | never | never | met |
| (b) flips, shells < 160; largest abs(s) | 3; 3; .078; .140 | 13; .2 | met |
| (c) flips, shells >= 160 | 0; 4 | 7 | met |
| **(c) seam patch, largest step, every window** | **up to .064** | .05 | **missed** from 241 - 248 on |
| (d) warnings; retries | 0; 0 | 0 | met |
| (d) L_top, L_mid against fsd2 | not judged: fsd2 ends at 120 | | |

## 2. The minima (09hk)

| cycle | 20 | 40 | 60 | 80 | 100 | 120 | 140 | 160 | 180 | 200 | 220 | 240 | 260 | 280 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| by > 5 %, opaque at cycle 0 | 1 | 2 | 4 | 2 | 6 | 2 | 6 | 7 | 6 | 7 | 9 | 7 | 10 | 9 | 12 |
| **by > 5 %, opaque at that cycle** | | | | | | **0** | | | | | | | | | **0** |

- **Other cells each time:** 78 different cells in these 15 cycles, 68 of them listed once, nine twice, one four times. A cell comes from well above its neighbours, is 5 - 13 % below them for 20 - 40 cycles, and rises again.
- **Why:** the list is that of cycle 0. 229,000 of its cells are no longer opaque at 300: the gas has moved on. All 12 were 11 - 118 deep and are now **.08 - 1.6 deep.** A thin cell that a cliff has just left may well be the darkest for a while.
- hydro_w exists only at 120 and 300, so the second row has two entries.
- **So the fixed list does not measure false cooling over 300 cycles.** The miss stays on record; for new rules I would take the opacity of the cycle itself.

## 3. The seam patch: CORRECTION to c129 and c131
I wrote that the SECOND SWEEP makes this flip and that with 1 sweep the patch is dead quiet. **True to cycle 160 only:**

| cycles | to 168 | 169-176 | 185-192 | 201-208 | 233-240 | 241-248 | 265-272 | 281-288 | 289-296 | 297-300 |
|---|---|---|---|---|---|---|---|---|---|---|
| fsd1, largest step | <= .003 | .004 | .027 | .034 | .047 | .057 | .051 | **.064** | .057 | .054 |

- E of its strongest cell at the end: 58.7 59.3 56.4 59.6 59.1 57.1 58.7 59.1 56.4: **period 3 again.**
- It grows for about 70 cycles, then stays at .05 - .06; with 2 sweeps it is at .7 - .9 from cycle 60 on. So the second sweep makes it come earlier and about 15x stronger; the cause lies deeper.
- Whether today's flux with 1 sweep has it too is not known: v_t ends at 120.

## 4. Flips over the whole run
Cycles 125 - 300: 0 - 7 in every window, shells < 160 at most 5, largest abs(s) .175 (cycles 253 - 260), no trend. The corner cell cools smoothly with its surroundings (3.15e4, 2.21e4, 1.42e4 at 120, 200, 300). Iterations fall slightly: 110, 107, 105 per cycle; 6.9 s/cycle.

## 5. The control that is missing, running
**now1:** today's flux, 1 sweep, same binary, rst 15 to cycle 300, vet_e every cycle, on 9587085 since 04:25; about 05:05 with its reading. It answers: does today's star have the seam flip and the same minima? It is t9l62 as all night, not a new star test.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

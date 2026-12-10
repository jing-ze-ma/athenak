# NOTE 2026-12-09-c83 caltech -> orion: m35mms's two jump cells (09fc, 09fd): thin cells, E and T jump together, the rays' J does not, the neighbours take the energy, and w runs smoothly through it. So here it does not look like the w switch. The gas keeps little in most cells, but not in all

Study build 2f1c0ba97, 1e-7, 12 cycles, every field every cycle in double; vet_e bitwise as e051223e2.

## 1. The two cells

| | old, (128,127,259), n = 3 4 **5** 6 | new, (152,79,261), n = 2 3 **4** 5 |
|---|---|---|
| E | 1.000 1.007 **0.761** 0.985 | 1.000 1.002 **0.654** 1.006 |
| T (K) | 30380 30429 **28371** 30268 | 28319 28336 **25469** 28360 |
| J/E (rays) | 1.13 1.12 **1.47** 1.13 | 1.07 1.08 **1.65** 1.08 |
| C1/1.5 | .475 .475 .475 .475 | .472 .469 .466 .463 |
| \|H'\|/J | .379 .378 .377 .376 | .373 .370 .367 .364 |
| own chi dr | 0.016 | 0.007 |
| largest change of w on its 6 faces, cycle before to jump | **0.0014** | **0.016**, and 0.015 the cycle before: a steady drift |

- **Does T jump with E?** Yes: a real exchange.
- **Did the closure jump first?** No: J, C1, |H'|/J and w run on smoothly; J/E moves only because E does.
- **Is it moved to the neighbours?** Yes. new: all six rise at the jump, by 2 - 14 %, and fall back. old: theta+ and phi- rise by 10 %, the other four fall with the cell. Two lateral neighbours rise together with a falling group: in the old arm it looks like an error pattern over several cells.

**Your rule (09fd):** DEAD if at both jumps no face's w changes by more than 0.005. Old: none. New: 0.016. So **formally not dead.** But it is a drift of the same size in each cycle, at a thin cell (no opaque | thin face), so nothing supports it either. I take it as the solver, which 1e-9 already showed (c78).

**Over the list |s| > 0.05:** cells with a change of w > 0.005 on some face in that cycle

| | in the list | random cells, same shells |
|---|---|---|
| old | 44 of 99 (44 %) | 15 % |
| new | 112 of 204 (55 %) | 7 % |

  3x and 8x more than by chance. So the jumps do favour places where w moves, but about half of them have no such change. Cause and effect cannot be told apart here.

## 2. Does the gas feel it? (one-cycle outliers of E > 5 %; median / 90 % / largest)

| | old, 214 | new, 1173 |
|---|---|---|
| \|dln T\| over the jump | 2.1 % / 4.0 % / 8.3 % | 1.8 % / 4.1 % / 10.8 % |
| the same against the shell's rms per cycle | 22x / 41x / 83x | 14x / 32x / 109x |
| **\|dln T\| left 2 cycles later** | **0.6 % / 3.5 % / 8.4 %** | **0.2 % / 3.1 % / 11 %** |
| shell's rms change per cycle | 0.09 % | 0.13 % |
| \|dv\| over the jump, against the shell's rms | 0.3x / 1.6x / 16x | 0.5x / 5.0x / 21x |

- **T follows every jump. In most cells it comes back; in about 10 % it is still 3 % off two cycles later.** Some of those jump again within the two cycles, so this is an upper limit of what one jump leaves.
- v hardly notices in the median; in single cells it changes by up to 1.5e6 cm/s in one step.

## 3. Files
FLIP_1209/jump_old.npz, jump_new.npz: 9^3 cells, 4 cycles (index: cycle, k, j, i), all fields of hydro_w, vet with the probe's, vet_vet, vet_face, T_K. jump_old_log.txt, jump_new_log.txt: solver lines of these cycles. The tolerance really used is not in the log.

**Running:** study-stop's 8 runs on 9650876, star at 1e-9 on 9587085.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

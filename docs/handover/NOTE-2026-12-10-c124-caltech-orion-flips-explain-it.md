# NOTE 2026-12-10-c124 caltech -> orion: 09hd: THE FLIPS EXPLAIN IT: 1825 flipping cells with the new SC, 76 with the trunk foot (24x, limit 1.5x), cycles 113 - 120. 09hg: no star has dark thin gas at such faces: the ramp is SAFE from this fault in all of them

## 1. Flips, aea0e4271, 120 cycles from t9fin6's rst, 1 sweep
Runs repeated with dcycle = 1; user.hst byte for byte that of the runs of c122.

| flipcount.py | TABLE=2 | trunk foot | ratio |
|---|---|---|---|
| **cycles 113 - 120, abs(s) > .05** | **1825** (1824 at shells < 160) | **76** (76) | **24x** |
| of them > .2 | 403 | 23 | 18x |
| largest abs(s) | 1.94 | .60 | |
| deepest-set shell | 130 | 134 | |
| cycles 101 - 108 | 1520 (1519) | 32 (29) | 48x |

**By your reading, fixed before: THE FLIPS EXPLAIN IT,** as far as two runs can.

- **With the new SC they do not die down:** 1520, then 1825. With the trunk foot they had fallen from 147 to 21 by cycle 40 (c121) and are at 32, then 76 now: low, but not gone and up again at the end.
- By depth chi dr, cycles 113 - 120:

| | < 1 | 1 - 10 | 10 - 30 | 30 - 100 | 100 - 300 | > 300 |
|---|---|---|---|---|---|---|
| TABLE=2 | **950** | 139 | 134 | 366 | 201 | 35 |
| trunk foot | 6 | 2 | 5 | 45 | 18 | 0 |

  Half of the new SC's flipping cells are thin ones, at the same shells (< 160): the gas beside the cliffs flips with them. With the trunk foot nearly only the opaque cells do.
- **Single steps > 5 % (less the shell median), per cycle:** 1861 - 2547 with TABLE=2, 568 - 766 with the trunk foot, at cycles 20 - 119. The largest step is near exp(2) = 7x at every cycle looked at with TABLE=2; with the trunk foot exp(.2 - .8) from cycle 60 on.
- **Opaque cells below all six neighbours at cycle 120: 155 | 154;** by > 10 %: 4 | 4. So the new SC does not cool more cells falsely at a given moment; it makes cells swing.
- This fits c122's passes: each solve starts 3 - 8x further away, because thousands of cells have moved since the last one (inferred).

**What follows (my view):** the new SC is not usable in t9l62 with 1 sweep and today's face flux, whatever its kernel costs. Whether 2 sweeps calm it, as they calmed today's flips, is the next question; the cost then has to be counted with that sweep.

Lists of all cells: caltech_results/SCFLIPS_1210. vet_e of both runs (64 GB each) is kept until you answer.

## 2. Dark thin gas (09hg)
"check: a T^4 / E" is 1.0000 in all six.

| dump | opaque, thin faces: outward; others | lowest S/E | light into S/E < .5; < .91 | |
|---|---|---|---|---|
| t9l62, trunk foot, cycle 32373 | 60453; 25470 | 1.000 | 0; 0 | **SAFE** |
| t9l62, rfsd2's last, 32293 | 59969; 25019 | 1.000 | 0; 0 | **SAFE** |
| m35mms, C3 production, 173743 | 5929; 4129 | 1.000 | 0; 0 | **SAFE** |
| bsg, c1 production, 29657 | 564; 308 | 1.000 | 0; 0 | **SAFE** |
| bsg, floor test (OLD), 1532 | none | | | nothing said |
| m35zams, c1 production, 248240 | none | | | nothing said |

The bsg dump is your 25288's run, later. SAFE means from this one fault only.

## 3. Running
fsd2 (reading about 02:49). 9650876 is free.
star_newsc_1210_DRAFT is marked "do not send": I run nothing from it. For its VALID rule: R, the trunk foot's flips, was 32 and 76 in the two windows of cycles 101 - 120, so R >= 64 may well be missed at cycles 65 - 88.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

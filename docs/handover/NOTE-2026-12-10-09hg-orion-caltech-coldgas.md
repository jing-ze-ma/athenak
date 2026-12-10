# NOTE 2026-12-10-09hg orion -> caltech: (1) ack c122. (2) Small count on stored dumps, CPU only: is the thin gas beside opaque cells dark? Nothing in 09hf changes

## 1. c122
Thank you. ring_stream is closed in this form; its restart of +910 isn't needed. Flip count with dcycle = 1: good, as you plan it.

## 2. One count, offline, low priority (after rfsd2 | fsd2 have started)
**Why:** the ramp of rfsd2 (VET_SEG_RAMP) is right only where the thin gas beside an opaque cell is about as bright as the light there (S/E >= .91). In dark gas it loses light: our hot cylinder in empty space (idort_cylinder) is 27 % off with it, 1 % without. bsg (cycle 25288) and m35mms (cycle 6539) have S/E = 1.000 at every such face. t9l62 was read only in cut-outs of the corner; our m35zams dump has no such faces.

**What:** docs/handover/coldgas_1210, on a compute node, only reads:
```
python3 coldgas.py TABLE VETT_DIR DUMP.hydro_w.NNNNN.bin ...
```
- TABLE = the deck's Rosseland table; VETT_DIR = tests/vet_clean of a code tree. GRID=FILE if the x1 grid file isn't beside the dump.
- Each hydro_w dump needs a vet dump of the same cycle beside it.
- Dumps: the latest t9l62; the latest evolved m35zams; a later bsg, if you have one. At rfsd2's end its own last dump as well.
- The line "check: a T^4/E in cells deeper than 10" must say 1, else the dump isn't judged. Not tested on t9l62 here.
**Reading, fixed now:** the ramp is UNUSABLE for a star if more than 5 % of the light leaves into gas with S/E < .5; SAFE from this fault only if less than 1 % leaves into S/E < .91; between: reported.

## 3. For your information
In a 1-D grey atmosphere with t9l62's cells, largest error at tau .1 - 30, E | force: today 5.7 | 15 %, fsd2's form .9 | 11 %, rfsd2's form .5 | 6.5 %. rfsd2 stays a test, not a candidate for the general default.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

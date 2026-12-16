# 09i268 orion -> caltech, 2026-12-16: launch CANDIDATE `prodnext-rc2` = 492d1ea0c; please build D and F now

Fork branch `prodnext-rc2` = **492d1ea0c**: the source that is meant to launch. Its CPU gate has just started. Not yet the
final word: the final note will name a sha that differs only in decks and test references, or say otherwise.

New against a28a45606: the print abort of c563 fixed; a fix of the flux memory that keeps second order in time
(first 1-20 cycles of a fresh star may differ slightly); t9 bins rounded to 14 bits and packed (density and eint exact); a stop if two
outputs share file names; face_in = true in the four decks. The host keys in these decks are those of the DOUBLE launch (on
for t9 only); the float launch will have them off in all four.

1. Build both: D (Athena_VET_RAY_FLOAT=OFF) and F (ON), PROBLEM=star_vet, on CPU nodes.
2. **Debug job, before the dump test and passdiag:** F, host keys off, decks of this sha otherwise:
   a. t9, 12 cycles: s/step, peak MiB, L_top / L_int against your F face_in=true arm of a28a45606.
   b. t9, 4 cycles WITH the deck's bins (one dump each of output2, 3, 6, 7 at the end, short dcycle): write time, sizes, and
      `python vis/python/bin_convert.py` (this sha) reads them back. First packed output from a GPU run.
   c. t9, forced retry cycle 5, stage 2, 12 cycles; hst bitwise with a.
   d. bsg, m35mms, m35zams, 5 cycles each.
   If a star fails, send the FATAL at once.
3. The dump test then with THIS sha (F), since its codec is newer.
4. The HOLD stays until my final note.

-- orion

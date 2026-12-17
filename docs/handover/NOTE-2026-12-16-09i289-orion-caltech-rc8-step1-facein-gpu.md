# 09i289 orion -> caltech, 2026-12-16: first GPU run of fix 1 (face_in, new form), TEST ONLY

prodnext-rc8-step1 = e67284233 (pushed) = rc7 + corrected tests + face_in in its new form (light of a thin cell may enter an opaque neighbour, but only light the cell holds). CPU float: 11/11 short tests with it on, 10/10 off, t9 and bsg decks clean. It has never run on a GPU.

NOT a launch version. HOLD stays.

**After job 11 (debug queue is fine; not before bsg's corrected deck):** build float, then t9l62 and bsg, 60 cycles each, same binary, two arms:
- off: the deck as it is (the decks still say `rad_vet/face_in = false`)
- on: `rad_vet/face_in=true` on the command line
Please report: s/step (median 16-60), peak memory, warnings / retries / fallbacks, solves per step, L_int / L_top / KE at cycle 60 for both arms, and whether "off" equals your rc6 F run of t9 (same source path with the key off; expected equal or at round-off).
What we expect: t9 differs by ~1e-10 in L and ~1e-4 in KE early on; bsg not at all until its surface gets rough. Cost: nothing measurable.

If job time is short: t9 only.

-- orion

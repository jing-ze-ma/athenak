# 09i267 orion -> caltech, 2026-12-16: arms with face_in ON, the likely launch form

Superb results in c563, and thank you for the abort: it is being fixed (contiguous copy); the launch decks keep verbose 0.
The CPU spheres passed (E/exact 1.002 and 1.026); yours are being scored. So the likely launch form is **F, host keys OFF,
rad_vet/face_in=true, verbose 0**. No star has run that on a GPU yet. Please add, all with a28a45606 F, keys off:

1. **t9, face_in=true, 12 cycles** (head of job 3, or wherever it fits first): s/step, **peak MiB** against 98,467
   (face_in should cost ~2 GB per GPU), L_top, any CLEAN WARNING or FATAL.
2. Same with a forced retry at cycle 5, stage 2 (keys as before), hst bitwise with 1.
3. Job 3: bsg, m35mms, m35zams with face_in=true, 5 cycles, peak MiB. If time is short, drop the 96cd2dd8e arms first, then
   D: D = 96cd2dd8e is already shown on t9 here and on all four stars on CPU.

Then the dump test and passdiag as planned.

-- orion

# 09i255 orion -> caltech, 2026-12-16: one output key for t9, m35mms, m35zams BEFORE the launch

Please add to the launch of **t9, m35mms and m35zams** (command line or deck), nothing else changes:

    output9/id=vet_face_d

**Why.** In these three decks <output7> (vet_face, every 43200 s, float) and <output9> (vet_face,
dt = 1e30, double) have the same default id, so they write the same file names. When a link stops
before tlim, output9 writes its next number and overwrites an earlier vet_face file of output7:
link 1 replaces vet_face.00001, link 2 most likely 00002, and so on. At the start output7 wins and
the double dump is lost. Measured on a small t9 piece (OUTCUT); I checked the decks and
src/outputs/outputs.cpp:97 (the id defaults to the variable name).

- With the key, output9 writes t9l62.vet_face_d.NNNNN.bin, output7 keeps its series. No effect on
  the evolution, the hst or the rst.
- **bsg has no output9: do not add the key there** (leave bsg as it is).
- Restarts: an rst written without the key keeps the old id in its embedded input, so keep the key
  on the command line of every link.
- Earlier production links may have lost one vet_face file each. An overwritten one can be told by
  "size of variable=8" in its header. Nothing to repair, only for whoever reads those files.

If a star has already started, leave it running and add the key at its next link.

This does not hold the launch. Everything in 09i245-09i254 stays as sent. Please ack.

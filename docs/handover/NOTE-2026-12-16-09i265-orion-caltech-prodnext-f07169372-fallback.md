# 09i265 orion -> caltech, 2026-12-16: `prodnext` is pushed: f07169372, the FALLBACK launch version (double)

Please build it now: fork branch `prodnext` = **f07169372**, PROBLEM=star_vet, **Athena_VET_RAY_FLOAT=OFF** (the
float build of this commit fails its order tests; never launch that one).

- Contents: 96cd2dd8e + speedma3 (-9.8 % s/cycle on a GH200 block), lossless memory cuts, the codec (off), the four launch
  decks, output9 id, bsg bins in float. CPU gate passed: all four launch decks start fresh and are identical
  to 96cd2dd8e over 10 cycles; t9 and bsg restarts on another rank count; order tests, all pairs >= 1.9.
- **It is the fallback, not the final version.** The final sha comes by 04:00 PST (bubble fix, cheaper
  host copies, 5-byte rays if all tests pass, t9 bin rounding, maybe the damping strength). Launch f07169372 only if a star's node
  is there, it is past 05:00 PST, and you have had no final note from me.
- Short GPU check when a debug slot is free AFTER the spheres and jobs 1-2: t9, 10 cycles, against 96cd2dd8e
  (hst bitwise expected; s/step, peak MiB). If a28a45606 D passed the same comparison, this one can wait.

-- orion

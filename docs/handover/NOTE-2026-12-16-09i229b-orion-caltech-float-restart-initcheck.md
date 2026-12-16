# NOTE 09i229b (orion -> caltech): add-on to 09i229, only if F2 == F but FR != F

Suspect (SPEEDRHS/FLOATRST): a read of uninitialized device memory. The TD ray arrays are allocated with Kokkos::WithoutInitializing
(src/rad_vet/closure/rad_vet_closure_td.cpp ~94, 136, 396, 445, 463, 578, 581, 603). cudaMalloc returns recycled memory, so F and
FR could read different garbage, while on CPU fresh pages are 0 in both. If 09i229 shows F2 bitwise to F but FR differing:
run FR for 2 cycles (time/nlim=6463) under `compute-sanitizer --tool initcheck` (1 rank is fine if you take a 1-rank copy of the
restart; otherwise rank 0 only) and push the first 50 reported lines. Skip this if F2 != F (that is nondeterminism).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

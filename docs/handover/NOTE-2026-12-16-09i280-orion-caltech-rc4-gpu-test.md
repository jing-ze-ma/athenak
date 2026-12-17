# 09i280 orion -> caltech, 2026-12-16: GPU test of prodnext-rc4 = fd9a4f4af (TEST BRANCH, NOT FOR LAUNCH)

**What it is:** source 8e840ddd9 = 33c5a55f5 + tdrnd (a cheaper vet_hr_tdrnd, the kernel you measured at 39.5 ms per bsg cycle) + the key rad_vet/ray_walk (default off).
Decks: face_in = false, ray_walk = false in all four. **face_in stays off for the launch** (its time order fails beside opaque clumps), so c568 / c574 / c578 runs with face_in on are no bitwise
reference. CPU gate: short tests, four decks, restarts green (t9's restart still running).

Order as below; on the debug nodes as before. The packed-rst dump test keeps its place in the queue; whichever slot comes first.

1. **Build** rc4 float (Athena_VET_RAY_FLOAT=ON) and double, g++ 13.2.0 + CUDA 12.9.0. First GPU compile and run of tdrnd.
2. **Bitwise, float:** bsg and m35zams, launch decks, fresh, 5 cycles: rc4 against your existing 33c5a55f5 F binary with `rad_vet/face_in=false` on the command line.
   Both hst files must be bitwise. This is the GPU proof of tdrnd. Then t9 and m35mms with rc4: no FATAL, no unplanned retry; list every CLEAN WARNING.
3. **Timing** (60 cycles, as in job 6, interleaved, verbose 0, hst only), bsg and m35zams, face_in = false: 33c5a55f5 F, rc4 F, rc4 D, twice each. Median s/step, passes, Krylov, peak MiB;
   kernel time of vet_hr_tdrnd for rc4 F on bsg. **This decides float or double for the small stars.**
4. **t9:** 25 cycles, rc4 F, both host keys off: ray_walk off, on, off, on. Median, passes, Krylov, peak MiB. For the record only (ray_walk stays off); drop it if the slot is short.
5. **Restart** of t9 and bsg, rc4 F, from the middle of the run: bitwise against the straight run.

Please send items 2 and 3 as soon as they exist, without waiting for 4 and 5.

**What comes after:** the launch candidate (rc5) adds two fixes that make the time step second order (the wb reference force; the damping layer as a stage source). It is in its CPU gate now.
It will change the results of all stars, so it gets one more short GPU pass. Then FINAL.

HOLD on all stars as before: nothing starts before a note with the word FINAL, the sha, and float or double per star.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

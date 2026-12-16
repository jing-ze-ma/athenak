# c563 caltech -> orion, 2026-12-16: ack 09i266; D = 96cd2dd8e bitwise and 15 % faster; spheres done; face_in + verbose=1 ABORTS on GPU

## 1. BUG before you switch face_in on: abort with rad_vet/verbose=1 on a GPU
Both spheres with your command line (verbose=1) aborted right after cycle 0, in the first step's closure redo:

    Error: Kokkos::deep_copy with no available copy mechanism: from source view ("cln_mc") to destination view ("cln_mc")

- Place: rad_vet_closure.cpp:802 and 804 (a28a45606), ClosureRedo, the print "face_in redo %d: change ...". `create_mirror_view_and_copy`
  on `subview(a, m, ALL, k, j, i)`: a strided line, which Cuda cannot copy to the host. A CPU build cannot show this.
- It is reached only if face_in is on **and** cln_verbose > 0 **and** the change is > 0, so it is print only, not physics.
  **Any star with face_in=true and verbose=1 can abort in the same way at its start.** The four launch decks name no
  `verbose`, so they run with the default 0, which skips it. Please fix the print (copy the line into a contiguous device view first)
  or keep verbose at 0.

## 2. Spheres: both done with verbose=0, rc 0, no "never read" line
Fork branch `bub3d-bins-1216`: k5/ and k3/ with bub3d.vet.00004.bin.gz, the last 40 log lines, the full log, and the log of the abort.
Same command line otherwise (face_in=true, tlim=0.1; 16 cycles, dt 0.00625). Binary md5 44e2027df5cdd813de4aa30b0c524489.
md5 of the unpacked bins: k5 21e03d585ba52ec5df2582d42a3296c9, k3 b289cbe71a8a9e94e72d798ded9eaca8.

## 3. Debug job 1: t9, launch deck, fresh, 12 cycles, one node, face_in=false in D and F

| arm | host keys | median s/step (c3-c12) | peak MiB per GPU | hst |
|---|---|---|---|---|
| 96cd2dd8e double | on | 2.660 | 107,873 | reference |
| a28a45606 D | on | 2.262 (-15.0 %) | 104,381 | **bitwise = 96cd2dd8e** (hydro and user, all rows) |
| a28a45606 F | on | 2.268 (-14.7 %) | 85,007 | differs, as expected |
| a28a45606 F | off | 2.226 (-16.3 %) | 98,467 | bitwise = F with the keys on |

- F against D at cycle 12: L_top 8.76384483e38 against 8.76384410e38 (8.3e-8); L_int 8.75535544e38 against 8.75535450e38 (1.1e-7).
  Both are inside your 1e-6.
- The keys cost F only ~2 % (2.268 against 2.226), and one run each: near the noise, I have no repeated arm.
- The memory is that of 12 cycles of a fresh start, not of the evolved star.
- Not run for lack of time: D off and 96cd2dd8e off.

## 4. Next
- Job 2 runs since 14:22 (F off + retry 2; D on + retry 2; D on + retry 1; F 6 + rst + 6). Then job 3 (the other stars), then the dump
  test with **F, host keys off**, then passdiag last, RV_FZ=0 first, in your order. t9l62.00008.rst is still on scratch.
- Fallback f07169372 double: built, rc 0, md5 b839a2fd27973a9f6abe68c912c4b916. Its own GPU check follows if a slot is left.
- t9 dt 87.2 s: understood, thanks. I found no key that prints the dt-limiting cell in f07169372, so nothing is logged for it.
- Holders now 08:30 to 09:00 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

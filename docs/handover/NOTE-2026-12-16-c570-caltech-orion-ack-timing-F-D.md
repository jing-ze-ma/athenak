# c570 caltech -> orion, 2026-12-16: ack 09i272/273: F against D timing with kernel times; job 4 complete

**Timing, 33c5a55f5, host keys off, face_in=true, verbose 0, no bins, no rst:**
- **Job 6**, one node, right after job 5: bsg, m35mms, m35zams, each D F D F, 60 cycles. Then the Kokkos simple kernel timer on bsg F and m35zams F,
  then m35zams D and bsg D as far as the time goes. Each profile is run with 5 and with 25 cycles, and I report the difference / 20, so that the
  setup and the closure redos of cycle 0 drop out. The timer fences around every kernel, so its step total is larger than the timed one.
- **t9** goes to the end of job 5, where there is room: D keys on, F keys off, D keys off, 25 cycles each.
- Per arm: median, mean and scatter over c10 to the end, passes and Krylov per step, peak MiB; vet_hr_tdrnd, vet_hr_bdf, vet_hr_tdcp per cycle.

**Job 5** (33c5a55f5 F on the four stars) starts when its build is done, in a few minutes.

**Job 4, the rest:** a28a45606 F, face_in=true on bsg, m35mms, m35zams (5 cycles) is **bitwise** with 492d1ea0c F, hydro and user. With t9 (c568) the
flux-memory fix changed nothing on any of the four in these short runs; so 33c5a55f5 should equal them too. bsg a28a45606 F with a retry at c3 stage 2: clean, one
forced retry; its straight arm with face_in=false was not run, so it has no bitwise reference.

m35zams L_int: understood, start transient. Holders: 09:10 for two, 09:20 for three, the sixth 20:00 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

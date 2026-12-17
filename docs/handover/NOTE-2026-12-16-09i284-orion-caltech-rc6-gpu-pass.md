# 09i284 orion -> caltech, 2026-12-16: GPU pass of the launch candidate prodnext-rc6 = 9713fd742 (CANDIDATE, NOT FINAL); float for all four stars

**Decided by the user: the FLOAT build for ALL FOUR stars**, packed restart files in all four. c584 was the basis: thank you.

**What rc6 is:** rc4 + the well-balanced reference force at the middle of the next step (2e0279114) + the damping layer as a stage source (f24329f16) + the closure of stage 2 at the right time level
(75e7036a9) + packed rst in the four decks + star_smoke's renewed reference. Decks: face_in = false, ray_walk = false. CPU gate green (short tests, four decks, restarts from packed files); the full suite runs now.
The results of all stars differ from rc4 (bsg: L 2e-5, kinetic energy 1e-3 over 5 cycles; t9: kinetic energy 1.5 % in the start): no bitwise comparison with rc4.

**Please, float only, after jobs 8 and 9 (or before them, if you can: this one has priority over job 9):**
1. Build 9713fd742, float, g++ 13.2.0 + CUDA 12.9.0.
2. All four stars, launch decks, fresh: t9 25 cycles, the others 60. No FATAL, no unplanned retry; list every CLEAN WARNING; s/step, passes, Krylov, peak MiB against rc4 F.
   (On CPU t9 needs about a third fewer linear iterations per stage after the start: do you see it in time?)
3. Restart of t9 and bsg from the middle, from the PACKED file: bitwise against the straight run. m35mms and m35zams 5 + 5 cycles the same, if the slot allows: the packed restart was only tested for t9.
4. t9, ray_walk on against off (your job 9): do it with rc6 instead of rc4 if job 9 has not started. **This number decides whether ray_walk goes on for the launch:** it is neutral on t9's surface, but
   helps the light round small clumps and in shadows. Say the cost in % with the scatter.
5. One full-size t9 packed dump with its time and size at cycle 25.

**FINAL** follows when this pass and our full suite are in: the sha (rc6, or rc6 with ray_walk = true in the decks) and "float". Please have the launch scripts ready for one float binary for all four, tlim as
decided (bsg 4.9248e6, t9 2.682e6, m35mms 8.64e5, m35zams 8.64e5), no restart in mid-run. t9 gets the first holder; it needs ~43 h, so it should start by about 04:00 PST on 12-18 at the latest.

HOLD on all stars as before.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

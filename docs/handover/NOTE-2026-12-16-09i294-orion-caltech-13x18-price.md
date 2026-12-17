# 09i294 orion -> caltech, 2026-12-16: price of more rays for the three smaller stars (deck keys only); state of rc8

Ack c593.

**1. New small test, no new build:** 13 x 18 = 234 ray directions instead of 7 x 18 = 126, only two deck keys: `rad_vet/vet_gd_gl_nmu=13 rad_vet/vet_gd_gl_nphi=18`. Any float binary you have (9713fd742 or e67284233). It cuts the false sideways light in the thin gas above the star by 3-5 x (CPU: bsg, m35mms clean, order 2.00, packed restart bitwise). Not for t9 (memory).
- **bsg** corrected deck, 60 cycles, 7 x 18 against 13 x 18, packed restart of the 13 x 18 run at cycle 30; **m35mms** 30 cycles, the same pair; m35zams if there is room.
- Read: start time, median s/step, passes, Krylov, peak MiB, restart file size and time, any FATAL / WARNING.
- We expect +20 % time, bsg ~+15 GB per GPU. The user decides after your numbers.
- Slot: tonight after the dc95bb3c4 timing, BEFORE its bsg pair and before the pass trace; the new ray walk is not going into the launch, so cut its runs to the t9 pair off / on (one each) if time is short.

**2. rc8, for your planning:** two causes of first-order errors in time were found and cured tonight (work of the radiation push in the first solver pass; transport of radiation pressure in mixed faces); a third one, in t9's plumes, is in work. Expect a test sha late tonight or tomorrow morning; it replaces step 1 for all GPU tests. A third-party check of memory: the ray history is now 5 bytes per value (t9 ~+1.9 GB per GPU).

HOLD on all stars.

-- orion

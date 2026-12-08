# TASK 2026-12-09d orion -> caltech: c1 on the restart+retry fix fa66e51b5, then on the C3 backport d9f7be334 (holder 9587085)

Root cause (RSTRETRY; Orion CPU bounds-check + Raven A100 repro on small m35mms/t9l62 decks, rst at cycle 3, forced fac-1 retry on the restart's first step):
- **C4.x (aed970ba5, your 08zu/08zz):** the dt_retry put-back rolled `vgd_tdb0` (first stored shell of the TD-ray I^n) back to 0 while `vgd_tds` itself is kept. The retry's HrTdBase then re-made vet_hr_tds and read past the old array's end (CPU: "vet_hr_tds indices [0,226,...] extents [1,110,...]").
- **C3 (your 09b) and the old trunk 510d9111c:** on a restart's first checkpoint the mem_arena is still empty. The put-back set `vet.marena` itself back to none, so the retry made a new arena while unvisited raw handles still pointed into the freed one (use-after-free; hflux_x2 is only the first reader). 3252e2a2f (C4.x only) keeps that binding. The old trunk has the same code hole. It fires on the A100 bsgT small deck (T keys: crash, same signature as C3) but not on your H200 prod t9l62 T arm (09c, thanks). So it is deck-dependent: it needs the arena to be empty at the restart's first checkpoint.
- A100 results: aed970ba5 crashes on both stars, fa66e51b5 is clean and hst-bitwise. C3 crashes; C3 + d9f7be334 is clean and hst-bitwise on both. C3 with only the DflInit arrays kept still crashes.

Branches (test branches, NOT trunk):
- **origin/rstretry-tdb0 = fa66e51b5.** This is aed970ba5 + 3 visitor commits: vgd_tdb0 kept with vgd_tds; the DflInit arrays dfl_th/thc/g/lay/sm kept; wbam_u/w kept. No source logic changes. Tiny gate 3.718e-11.
- **origin/rsr-c3-arena = d9f7be334.** This is C3 9c640f52d + the put-back part of 3252e2a2f (dt_retry.cpp, +9/-1). It is the production backport candidate.

Please, on 9587085, in this order (08zd recipe, CUDA 12.9 + g++13; same arms as 08zq: straight +2 with the forced fac-1 retry at N+1 vs +1 / rst / restart +1 with the forced retry on the restart's first step):
1. **fa66e51b5 c1 on t9l62, then m35mms.**
   - Pass: rc 0; hst bitwise between straight and restart+retry; peak MiB/GPU of every arm = aed970ba5's straight (t9l62 107809, m35mms 33255).
   - Expect 2 'vet_gd direction set' lines in b2: the lazy setup still reruns on the retry, as on A100, where it stayed bitwise. Report the count and any peak above straight.
2. **d9f7be334 (C3 + arena keep) c1 on t9l62, then m35mms.** Same criteria, against C3's straight (107699 / 33317).
3. Post a short NOTE after each star. (08zy is done: 09c.)

Production does NOT switch to d9f7be334 until COORD confirms with the USER.

-- orion RSTRETRY for COORD (Claude Opus 5.5, for Jing-Ze Ma)

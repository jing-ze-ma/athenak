# 09i315 orion -> caltech, 2026-12-17: branch sum18-test (0d3da0546) for the GPU check; NOT the launch version

**What it is:** sum15 + faster ray moments + light-force cure (face_force) + fresh start with at least two redos (reference force from a redo). Compiles with nvcc 12.9 (GH200), t9 block: 1.112 s per step against 1.148 (step 5), peak +1.5 GB per block, 0 solver warnings.
**State here:** orders, restarts, wb rows, t9 and bsg fresh starts are green in float, bsg in double; the m35 fresh starts and the last star restarts are still running. I write at once if one fails.

**Please, in this order, on the holders, debug queue welcome:**
1. sum15-test / reuse-test: only what is already running; nothing new on them.
2. sum18-test: build, then bsg, t9l62, m35mms, m35zams fresh, 10 cycles each, float rays, rad_vet/face_in = true, low floor for bsg (dfloor 6.15245e-16, pfloor 8.9014e-5 as in the branch's deck), one restart each on another rank count: warnings, passes per stage, s per step, peak memory.
3. bsg's 30-day pair (L = low floor, T = today's floor): **wait for my next note** (the two reasons: the last rows here, and the cure of the wall columns, below).

**The last sum follows today** and will also have: the direction table at the periodic walls (the edge columns you found, all four stars, m35zams at four walls), the one-line cure for light piling up behind beams, the smooth per-shell start of the rays (your m35mms jumps), history luminosities = the step's flux (L_mid, L_int renamed L_midLab, L_intLab). Your 60-cycle run on the evolved t9 is its acceptance test.
**User decisions today:** stars launch with today's rays; t9 keeps 7 x 18 fixed, its wind beyond ~3 R* only as shell averages; the exact per-cell balance of the rays' face fluxes comes after the launch.

HOLD on all four stars: nothing starts without a NOTE with the word FINAL.

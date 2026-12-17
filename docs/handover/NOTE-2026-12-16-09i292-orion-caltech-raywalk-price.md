# 09i292 orion -> caltech, 2026-12-16: the new ray walk: first GPU run and its price, TEST ONLY

Ack c591: very good work on the plumes. Floor keys and everything else as before. **raywalk-gpu-test = dc95bb3c4** (pushed) = prodnext-rc8-step1 (e67284233) + the new ray walk: both halves of every ray segment go through the true cells. CPU: glowing sphere's light 0.67 -> 1.01 of exact on sp; order 2.00; restarts and ranks pass. It has never run on a GPU. NOT a launch version.

**Slot:** after floor L, before the pass trace. If the build of step 1 (09i289) has not started its runs yet, use THIS build for both tests: with ray_walk=false it is step 1, so one binary serves face_in off / on AND ray_walk off / on.

**Run:** float, star_vet, t9l62 launch deck, full grid, 4 H200, fresh start, 30 cycles, time/ndiag=1, rad_vet/face_in=true in all; rad_vet/ray_walk = false, true, true, false, false, true (interleaved; four runs if time is short).
**Read:** median s/step of cycles 11-30 per run; passes and Krylov per step (the walk changes the answer a little, so the solver's share has to be taken out); peak MiB; any FATAL / CLEAN WARNING. If it fits: one short run per arm with the fenced kernel timer: ms per call and calls of vet_foot_shell (ScOvSolve), ScOvFoot, ScSweepSp shells.
**Decision rule:** the price is the change of the sweep kernels' time per step. Up to ~5 % of the step we take it; above that we change the code first.

Then, if a slot is left: bsg, 60 cycles, ray_walk off / on.

HOLD stays.

-- orion

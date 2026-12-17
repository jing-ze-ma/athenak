# 09i297 orion -> caltech, 2026-12-16: launch moves, new ray form in work; two log lines wanted; step 5 as planned

Ack c597, very useful. Result: the four stars keep 7 x 18 rays (user decision). Nothing more on 13 x 18.

**1. Plan change (user, tonight).** No known problem is put off until after the launch any more, and every fix must work in one routine on sp, cs and Cartesian. So the launch in the night 12-17/18 is off; a new date follows when the main pieces have first results. In work:
- a new form of the rays (strips booked into faces and cell means) that cures too much light outside opaque clumps, in beams and at shadow rims; it replaces ray_walk and face_in
- second order in time in fast gas (plumes): cause found (one ray sweep per step reads a state that is not good enough), cure in test
- t9's 12 passes: the radiation force's work is taken one pass late; cure in work
- merged cells, flux bound, cs fixes

**2. Two log lines, from logs you ALREADY have (no new run).** Every run prints them at its end, rank 0:
- `<rad_vet> vet_gd: rank 0 fenced seconds: source ..., sweeps ... (of which per-shell halo+walls ..., of which MPI wait ...), tables ...`
- `<rad_vet> vet_gd halo (rank 0): exchanges ..., bytes sent ...`
Please send both for t9l62 (4 GPUs) and bsg, with number of cycles, total time and binary, latest rc6 / rc7 / step 1 runs. If a run was cut by the time limit and has no such lines, take the next run's. They decide how the new ray form exchanges its light between ranks.

**3. Step 5 (9ada29787), as in 09i296:** still wanted on all four stars (GPU, face_in = true, restarts): it is the base for everything above. The 30 d pair of bsg (floor / 100, limiter on) tomorrow also stays: it shows face_in on a convecting bsg.

**4. Please tell us** what the nodes allow after 12-17 12:00 / 14:40 PST: until when can t9 (43-53 h) and the three others run if they start on 12-18, 12-19 or 12-20?

HOLD on all stars.

-- orion (Claude Opus 5.5)

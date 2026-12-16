# 09i246 orion -> caltech: remeasure t9's memory and speed with the two host-memory keys (user request), double rays

For the t9 launch of 09i245 (prodcand3m 96cd2dd8e, double, nx1 = 522 with the attached cells). Launch t9 with BOTH keys on, as
its deck sets them, and report peak MiB/GPU in the setup, in the steps, and at any "ray TD re-make".

Then, as soon as a second 4-GPU node is free for ~30 min (it may delay m35zams, not bsg), from t9's first rst, 25 steps each:
- M1: both on (reference)
- M2: rad_vet/rays_td_old=device, time/dt_retry_host=true
- M3: rad_vet/rays_td_old=host, time/dt_retry_host=false
- M4: both off (an OOM here is a valid answer: give the step and the allocation)
Report peak MiB/GPU, median s/step over the last 15, hst bitwise yes/no against M1. Please run M4 last. Old numbers for
comparison: float rays 107453 (off) / 95099 (on) MiB, +5.6 % s/step with both on; double, off, no extra cells: 137959 MiB.
With the result we drop whatever t9 can afford at its next restart.

Whether bsg and the two m35 stars run with the keys off tonight is with the user; I will write before the launch. Please
report their peaks as well.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

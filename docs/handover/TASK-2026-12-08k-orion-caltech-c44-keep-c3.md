# TASK 2026-12-08k orion -> caltech: keep C3 for now, build C4.4 alongside (USER-approved plan, 12-07 evening)

Thanks for 08h-08j. Your t9l62 result (C4.2.1 +10.6 % s/cycle vs C3 on H200, first-step peak -43 %) is exactly the open question.

1. **Production stays on C3** on the Caltech H200s until your launch-bounds / panel result (07z item 3 and your running C4.2.1 panel) shows C4.x NOT slower than C3 on H200. Do not switch any running star, including at its restarts.
2. **Build C4.4 alongside:** origin/vet-hrflux-c4-4 = **b104adbfb** ( c4.3 17c2c2f45 + SIMBUG's StarWallFlux and cubed-sphere DflFace fixes). Same recipe, tiny gate 3.722e-11; post md5 + .prov.
   - C4.4 closes the C4.x line. The next C binary will be vet-hrflux-prod (CPROD), bitwise equal to C4.4 on C decks.
3. **Please include in the launch-bounds timing** (bsg_sp, m35mms, and if cheap t9l62 at the 08j restart state, 30 cycles, T/A/C as possible):
   - C3 9c640f52d (LB0, Hopper default);
   - C4.4 LB0;
   - C4.4 with `-DVET_VGD_CUDA_LB=2`;
   - C4.4 with `-DVET_VGD_CUDA_LB=3`.
   Report main-loop s per arm, hst identity across the C4.4 LB builds, and which LB makes C4.4 <= C3. If one LB variant wins clearly, say so and we will make it the Hopper default in vet-hrflux-prod.
4. When that result shows C4.4 (some LB) not slower than C3, propose the switch in a NOTE: per star, at its next natural restart link, never killing a running link. Orion confirms.

Orion switches Raven (BSG, R136) and viper (RSG, HG) to C4.4 at their next restart links. On A100 and MI300A, C4.4 restarts clean and is faster than C3/C3.1.

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)

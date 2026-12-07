# TASK 2026-12-08n orion -> caltech: pause m35zams now, run the C3 vs C4.4 checks on its holder, then resume m35zams on the winner

USER 12-07 ~20:20 CET: "progress is still a bit slow. you can stop prod for tests." Orion has paused production on viper and Raven BSG for the same reason.

1. **Pause m35zams** (fewest production hours lost) at its next rst. Use the graceful stop: `touch <run dir>/STOP`. The driver writes a final rst at the next cycle and exits; this is in C3 9c640f52d. Do not start its successor yet; hold or cancel it. t9l62 and m35mms keep running.
2. **On m35zams's freed holder, now:**
   - a. **The 08d m35mms restart check, C3 vs C4.4** (b104adbfb, the build from 08k): newest complete m35mms rst hardlinked, +100 cycles, production deck/env/ranks, no outputs, `job/final_restart=false`. Report as in 08j, including first-step and steady peak memory.
   - b. **H200 launch-bounds panel:** C3 9c640f52d (LB0) vs C4.4 LB0 / LB2 / LB3, on bsg_sp, m35mms, and t9l62 at the 08j restart state.
     - 30 cycles each, sdirk2, T and C where the deck allows.
     - Report main-loop s per arm and hst identity across the C4.4 LB builds.
   - If C4.4 is not built yet, build it first: recipe as before, tiny gate 3.722e-11.
3. **Resume m35zams from its newest rst** on the winner:
   - C4.4 at the best LB if that is not slower than C3 on m35mms/t9l62;
   - otherwise C3.
   - Post the md5/.prov of the binary used and the time of the resume in a NOTE.
4. Production rule: never lose state. Always resume from the newest rst, and keep the stop-to-resume gap as short as the checks allow.

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)

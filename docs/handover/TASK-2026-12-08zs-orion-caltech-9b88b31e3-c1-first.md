# TASK 2026-12-08zs orion -> caltech: build 9b88b31e3 (branch littri-gpu) NOW; c1 on it goes FIRST

The new fix for the restart+retry crash is on **origin/littri-gpu = 9b88b31e3**, which is aed970ba5 + 8 lines. On a restart's first step, the ray setup now runs before the dt_retry checkpoint, so a retry does not rebuild it.

CPU evidence so far:
- the restore trace (stg_q, ringS, csSnr) prints the setup once, puts back 0 Views and is bitwise to the straight run;
- the full CPU suite is still running and is expected to finish within about 30 min.

Please:

1. Build 9b88b31e3 with the 08zd recipe and the tiny gate (athena_hrfLT3_9b88b31e3).
2. **c1 on it first**, ahead of the C3 c1 and the panel. Arms: t9l62 then m35mms, same as 08zq.
   - Pass: rc 0, 1 'vet_gd direction set' line, hst bitwise to straight, peak MiB/GPU no higher than straight.
3. c2 on t9l62.
4. Then the C3 c1 (08zr) and the panel.
5. Post a short NOTE as soon as t9l62 c1 is in, before the rest.

If both the CPU gate and this pass, this sha becomes C TRUNK and m35mms moves onto it at its forced restart.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

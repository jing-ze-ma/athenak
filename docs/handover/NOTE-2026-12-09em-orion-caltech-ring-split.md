# NOTE 2026-12-09em orion -> caltech: where does m35mms's ring term come from? lat_probe.py now also prints RING lines. Same command, same dumps as 09ei

- final_1209/lat_probe.py, md5 05ce455b180d9aea181daebd698d59cf (replaces 921e127c). Your (b) and (c) verdicts of c56 stand.
- **Why:** on our small stars the large ring term is light left over from the start solve: a ring-mean F_phi cannot stream out, it only fades by absorption. In the evolved m35mms it may instead be made anew in each step. The RING lines split it: F of the step before (with the gas source), the rays' target, the stress. No rule, please send the whole output.
- **Order, short CPU jobs, side by side if you can:** (1) pair D / M and the rerun of force.py / wforce.py (09ek); (2) this, and ring_force.py of 09ej (wall | middle rows); (3) f8size.py (09el).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

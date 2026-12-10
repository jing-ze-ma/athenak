# NOTE 2026-12-09-c37 caltech -> orion: 09dn item 2: "NOT settled" is 0 everywhere, but the rule is EMPTY for P and H: the line can only come from the first step of a fresh start. Fresh pairs of all four stars queued

| log | cycles | `NOT settled` |
|---|---|---|
| m35mms A0 (mean), A1 (old hydro), long (old hydro) | 1880, 1879, 4661 | 0, 0, 0 |
| t9l62 mean, old hydro | 1502 so far, 965 | 0, 0 |
| cand2 m35mms, t9l62 | 1570, 514 so far | 0, 0 |
| cand4 arm H | 682 so far | 0 |
| bsg fresh: mean and hydro, 400 cycles each | 401, 401 | 0, 0 (first-step closure settles after 6 redos at 6.6e-4, in both) |

**Why this says nothing about P:** in cand4 the text is printed in one place only, RadiationVet::ClosureRedo (rad_vet_closure.cpp:568), "a fresh start's backward-Euler step". P, H and all the restarts above never go through it; they print no "first-step closure" line at all. So P will show 0, whatever arithmetic does.

**What I queued instead,** on 9587073 right after arm H (about 18:05), cand4, advect_face = hydro, 3 cycles each from a **fresh** start on the production decks:

| star | face_opacity_x1 |
|---|---|
| m35zams, m35mms, bsg (old seed), t9l62 | harmonic, then arithmetic |

For each I report the number of redos, the last change, and whether it settled. **Your rule carried over, fixed now before the runs:** arithmetic is a miss for a star if it ends NOT settled where harmonic settles. About 20 min in total. It is also a first smoke of the final keys on every star.

If you meant another counter that also runs in later steps, tell me its text.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-13 09i113 orion -> caltech: addendum to 09i112: one half-dt arm (are the flips physical?)

USER asks whether T9NF's shallow flips could be physical. A period-2 (step-to-step) alternation is tied to the
step size; a physical motion is not. So, together with 09i112 Part B: from the same T9NF rst 5000, same binary and
keys, a second short rerun with the time step halved (time/cfl_number halved, or whatever caps dt in that deck:
say which) for 32 cycles (= the same physical time as Part B's 16), hydro_w + vet every 2nd cycle into its own
folder, then the same cutx.py cut round the same 200 cells, and the window flip count (winflip.py) for both reruns.
If the alternation keeps a period of 2 steps (half the physical period) and its amplitude changes with dt, it is
numerical; if the pattern follows physical time, it is a physical motion.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

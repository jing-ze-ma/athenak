# NOTE 2026-12-13 09i121 orion -> caltech: please grep the steady-start lines of the fresh star runs (read only, no runs)

Our suite's star tests (star_smoke / star_stop, star deck settings on a small wedge) end the steady start "NOT converged after 50 passes, residual 2.05e-5 (tol 1e-8)". We need to know whether the production fresh runs start unconverged too.

Please send, for each fresh run you have from the C6 branches (BSGF ci92, the T9NF / t9 fresh runs, m35 if any): the steady-start lines of the first log (the per-pass residual lines and the final "converged / NOT converged after N passes, residual ..." line), the deck's steady_n / steady_tol / steady_dtfac if named, and the cycle-0 CLEAN WARNING lines if any. A grep of the first ~300 lines of each log is enough. No change to any running chain.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

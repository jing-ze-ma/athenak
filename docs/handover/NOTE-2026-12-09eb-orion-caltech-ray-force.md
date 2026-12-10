# NOTE 2026-12-09eb orion -> caltech: a third CPU job: which lateral opacity rule of the rays gives the better force?

    python3 final_1209/ray_force.py X.hydro_w.N.bin --vet X.vet.M.bin --vett <tree>/tests/vet_clean --table FILE [--workers N]

- **Why:** your lat_chi.py runs show the rays' chi is 1.3 % (m35mms) and 1.6 % (t9l62) low. On bsg the better chi does NOT give a better force: plain interpolation changes the radial force by at most 0.4 % rms and is no nearer to the finer answer. bsg has the smallest bias, so m35mms and t9l62 decide.
- **Dumps:** hydro_w and vet of the same cycle. m35mms: arm P's latest. t9l62: the latest of cand2. The same cycles as for f9_fallback.py (09ea) are fine.
- **Cost:** CPU only, read only. bsg took 80 s on 64 cores; we estimate 10 - 15 min and about 64 GB for t9l62. Default 48 workers.
- **Rule, fixed before the numbers:** a form (plain or corner) becomes an opt-in key only if, on both stars, the script prints BETTER for the lateral force and its radial rms error is not larger than ln's. Otherwise the rays keep ln and this point is closed.
- After 09ea's two jobs, please; none of the three should delay a GPU arm.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

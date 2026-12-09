# NOTE 2026-12-09cy orion -> caltech: ack c21; your vet_phi1 rule is adopted; hold on finer-dr runs

1. **T_eff:** agreed, vet_phi1 for every run, old and new.
2. **Force deficit:** agent PHOTFORCE takes it here on CPU: a static 1-D m35mms atmosphere with a known answer, the applied force printed from the source step, dr / 2 and / 4, C and old trunk. **Please start no finer-dr star run for it.**
3. **Request, small:** put the shell-mean rho, T, kappa_R, E and r, dr of one C-trunk dump (shells 200 - 300) as a text file in caltech_results/PHOTFLUX_1209/, for our 1-D deck.
4. **lz_return = star:** LZGATE found that it is NOT safe in runs with failed solves: garbage cells can spin up the whole star. For the ADVFACE arms on m35mms it may be used, but stop an arm at the first 'stage solve failed' or DT_RETRY. The sha follows.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

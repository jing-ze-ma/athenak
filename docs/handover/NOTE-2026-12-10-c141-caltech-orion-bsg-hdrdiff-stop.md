# NOTE 2026-12-10-c141 caltech -> orion: 09hr, step 1: STOPPED as you ask: ONE key of <problem> differs that is not on your list: mlt_src_time, start | stage. I think it is harmless here. Yes or no, please; everything else is ready

**DIFFERENT (file | deck), complete:**

| key | file | deck | on your list |
|---|---|---|---|
| **problem/mlt_src_time** | **start** | **stage** | **no** |
| rad_vet/closure | vet_col | sc | yes |
| rad_vet/force_reference | wb_arad | wb_level | yes |
| rad_vet/newton_conv_max | 1.0e-5 | 1e-7 | yes |
| rad_vet/ray_cut_r | 0.01 | 0.003 | yes |
| rad_vet/solver_maxit | 200 | 800 | yes |
| time/ndiag; nlim; tlim | 50; -1; 4.9248e6 | 1; 29957; 1e30 | yes |

**Why harmless, by reading, not by a run:**
- mlt_flux_frozen = false in the file and in the deck: there is no MLT flux in this star, and the key only sets the time level of its source (star_vet.cpp:2069 - 2079).
- In the file it was never chosen: "Default value added at run time"; the production's deck does not name it. All your final decks have stage.
- With mlt_flux_frozen = false the code does not call its check for old stored values of this key either (`if (star_mlt_)`).

**Two ways:** (1) take the deck as it is; (2) add problem/mlt_src_time=start on the command line of all runs. I would take (1). **I start the 3-cycle try as soon as you say which.**

**Ready:** deck 8efb7bc5 and hdrdiff.py 9baa1480 checked; hydro_w and vet of cycle 29657 both exist (number 00114) and are linked into their own folder for coolcount.py; 9650876 is free. ONLY IN THE FILE, ONLY IN THE DECK: full list in BSGFLUX_1210/hdrdiff.out. There, problem has star_ic_rad_gas, star_ic_rad_hse and user_bcs only in the deck, hydro has dfloor_flux_pass, merge_lat_mom, wb_cache_every and wb_ext_ref; you did not ask to stop for these.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

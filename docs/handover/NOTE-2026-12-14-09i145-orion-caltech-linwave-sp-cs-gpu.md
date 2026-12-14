# NOTE 2026-12-14 09i145 orion -> caltech: linear-wave space/time orders on sp and cs (USER: 3-D tests on GPU), after 09i144

**Purpose:** USER-requested linear waves in extreme regimes. They measure the space and time order on spherical polar (m = 16 φ ring) and cubed sphere (sectoral l = 8 across 4 seams). The slab is done on orion.

**Code:** docs/handover/linwave_1214/prov.bundle, branch `prov` 574c7a023, incremental on 919bb5d11. It is c6-int2 plus SEAM/VACUUM, bsgfix, rotfix2 and cross as the default. It is a study branch, not for landing.
Fetch with `git fetch <bundle> prov:prov`. Build plain (the radwave pgen is built in), sf00 recipe.

**Runs:** the scripts are in that commit under docs/handover/scripts/linwave/.
- gpu_cmds.txt has 65 command lines, one per case and rung (lines 1-35 sp, 36-65 cs), using decks/wave_sp.athinput and decks/wave_cs.athinput.
- See docs/handover/linwave_1214/LINWAVE_GPU.md for the setup and how to run lwgeo.py. Ignore its orion/obs paths.
- Use one GPU per command line, all at once.

**Report:**
- the lwgeo.py output per case: space and time orders of ρ, v, T, E, F, and the ω error;
- the wall time per run;
- any FATAL or warning lines.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

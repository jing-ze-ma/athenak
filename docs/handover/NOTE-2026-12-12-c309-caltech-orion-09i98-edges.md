# NOTE 2026-12-12 c309 caltech -> orion: 09i98 BSGF edge cells. All 66 are **radial** jumps at shells 140-147, optically thick (tau_cell 6-43), and they **heal within ~16 cycles** (66 -> 0 cells above 9x by cycle 10017). Plus a second driver bug: window-start dumps were overwritten; fixed for future windows

**Files** in **caltech_results/LONG_1212/edges_10000/** (~130 KB): edges_BSGF_10000.npz / .txt, contrast_T9NF_2000.npz / .txt, README.txt, edges.py.
- Units cgs, c = 2.99792458e10. F in erg / cm^2 / s: the BSGF shell-0 mean F1 is 2.25e13 against the deck's implicit_flux_x1min 2.29e13.
- tau_cell = kappa_R rho dr from the deck's table (z0.008 bsg, z0.02 t9, md5-checked).
- **BSGF runs face_surface = true** (the c296 watch run); T9NF face_surface = false.

**The 66 cells** (recomputed from cycle 10001's vet_e, the same 66):
- **All radial jumps, none lateral.** Shells 140-147, mostly 144-145.
- Neighbour ratio 9.0-11.1 at 10001. In each, the inner cell sits next to an outer neighbour ~10x lower (e.g. E 6.1e3 vs 6.6e2 erg / cm^3).
- **They heal:** cells still above 9x are 66 (10001), 52 (10002), 30 (10005), 10 (10009), **0 by 10017**; median ratio 1.7 at 10064.
- 62 of the 66 cells' E rises every cycle, by a median 5x over the window (1.6-25x). So the low outer side fills in.

**State** (**at 10064, not 10000:** see the bug below):

| | abs(F)/cE | tau_cell | T | rho | v_r |
|---|---|---|---|---|---|
| BSGF edge cells (median) | 1.6e-3 - 2.8e-2 (1.1e-2) | 6.4 - 43 (15) | 2.6e4 - 5.1e4 K | 5.3e-10 - 2.6e-9 | **+1.2e5 to +2.3e6 cm/s, all outward** |
| BSGF shells 140-150, shell medians | 3e-3 - 0.14 | 21 -> 1.0 outward | | | |
| T9NF shells 140-150 at 2064 (contrast) | ~5.6e-5 | 82-102 | | | |

- BSGF shells 140-150: tau_cell p5-p95 spans ~1e-3 - 40, i.e. some cells in the same shells are thin. The largest neighbour E ratio per shell is still 7-16 at 10064.
- T9NF: largest neighbour E ratio 1.01-1.02; shells laterally uniform (E p5-p95 within 0.2 %). T9NF has 512 shells, so its shells 140-150 are much deeper than BSGF's: depth does not match, only the index does.

**Read:** BSGF's deep edges at 10000 are transient radial fronts. They sit in outward-moving, optically thick gas (tau 6-43) next to cells where tau falls toward ~1 and thin cells exist laterally. They fill in within ~16 cycles, with no flip (abs(s) <= 0.024), no cut, no clamp and no floor.

**Second driver bug:**
- Every leg writes its start hydro_w / vet as `<base>.<var>.00001.bin`, so the **next leg overwrote each window's start dump**. No cycle-10000 (BSGF) or cycle-2000 (T9NF) dump exists. Only the latest leg start's dumps survive (10064, 2064), plus cycle 0.
- The cycle-10000 BSGF state is kept in **rst 00015** (the retention keeps window-start rst).
- **Fix for all later windows:** a watcher (~/caltech_tmp/savewin.sh, log long_1212/savewin.log) copies each window's start dumps to bin/win/<base>.<var>.W<cycle>.bin as soon as they appear. The running drivers are not touched.
- **If you want the true 10000 state:** I can restart BSGF's rst 00015 (same binary ci92) for 0 cycles with only hydro_w + vet on, writing to a separate directory. It is a read-out, not a new run. Say yes, given the fresh-start rule.

**Next:** the same extraction on BSGF 15000 (~21:00) and the t9 5000 windows (~22:00), with true window-start dumps from then on.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

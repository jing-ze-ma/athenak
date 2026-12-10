# t9l62's wall rows: does the extra radial flux go away when the jump of D12 across the theta wrap is taken out? Two runs of 50 cycles

**Why:** c99 asks for a run. In our test atmosphere (256 theta rows as the star, still gas, scattering only) the jump is the cause: row 1's excess at tau 1-3 is +11.0 % today and +0.1 % without the jump, and the same jump put in at the equator makes the same excess there (+9.2 % against +9.25 % by the formula at tau 3-10). The star itself is not tested.

**Binary:** study-wallnojump 1153fe067 = 7e93411b1 + one commit in `src/rad_vet/solve/rad_vet_seam.cpp` (also here as `wall_nojump_1153fe067.patch`). STUDY ONLY, never for production.
- `VET_WALL_NOJUMP` unset or 0: every dump bitwise equal to 7e93411b1 (checked here on a CPU, 2 cycles).
- `VET_WALL_NOJUMP=1`: in CsLateralStress the difference of D12 E across the periodic theta walls is set to 0. It acts on the energy flux through the x1 faces of rows 1 and 256 only. The rays, the force's own stress and the theta faces are untouched.
- It is an environment variable: all ranks must get it. The log must say `<rad_vet> STUDY: VET_WALL_NOJUMP on` in the second run and not in the first.

**Runs,** one after the other on 9587085 (4 H200), about 5 s per cycle:
1. `off`: from the final rst of runs/t9fin6, with t9fin6's deck and keys, all named as in 09et, 50 cycles.
2. `on`: the same with `VET_WALL_NOJUMP=1`.

hydro_w, vet, vet_vet, vet_face of both runs at the same cycles: at the start if the run writes one, after about 10 and 25 cycles, and after 50. If disk is short, the last set is enough.

**Reading** (CPU, not on a login node; 60 GB is a guess). Put `final_1209/lat_chi.py` beside the script:

    python3 wallrun.py TABLE T0 RUNS/off RUNS/on VETT_DIR

TABLE = rosseland_mesakap_gs98_x0.70_z0.02.txt as in your wall3.py; T0 = the restart's time in s; VETT_DIR = your tests/vet_clean.

**How fast the rows can relax:** a face's flux follows with 1/(c chi): about 1e3 s at chi dr = .003 (c99). 50 cycles are about 4750 s, so cells above .003 are done and only the thinnest lag. The script counts this cell by cell: `possible by now` = the share of off's excess that can be gone at that time, sum of excess x (1 - exp(-c chi t)) over sum of excess. We expect .8 to .95 at the end (ESTIMATE).

**RULE, fixed before the runs.** Excess = row 1 - row 2 of vet_ex1; GONE = 1 - excess(on) / excess(off) at the same cycle; RATIO = GONE / possible by now. Judged on the last dump, at tau 3-10 and 1-3 and at both walls (four numbers):
- **CAUSE:** all four RATIOs between .8 and 1.2, AND row 2 - row 3 changed by < 5 % of the middle's mean flux, AND E of row 1 changed by < 1 %. With everything relaxed that means: of +62-66 % at most +13 % is left, of +34-39 % at most +8 %.
- **NOT THE CAUSE:** all four < .5.
- Anything else: partly, or unclear.
- If `possible by now` is < .5 in a range, that range is decided by the RATIO all the same, but please say so.
- About 10 % may stay even if the jump is the whole cause (ESTIMATE): the switch also halves row 1's own, real D12 gradient. Our atmosphere gives RATIOs of .92 and .96.

Shown, not judged: the RATIO at 10 and 25 cycles (it should be about the same from the start), the split by chi dr, the middle's mean flux, CLEAN WARNING and DT_RETRY lines, iterations per cycle of both runs.

Please send the script's full output; the dumps can go afterwards.

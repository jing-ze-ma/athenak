# t9l62's flips: do they end when stage 1 sweeps the rays twice? Three runs of 24 cycles and two of 1 cycle

**Why:** in t9l62, 237 opaque cells at cliffs flip: E goes up and down by more than 5 % from step to step (c80, c81). Today the rays are swept once in stage 1, from an E that is extrapolated from the last two steps, so the light answers one step late. In WAVELIN's small cases (today's flux, flat cliffs) a second sweep in stage 1 ends 7 of 8 flips, all of those 10-100 deep; some cliffs 100-300 deep still flip. The star's 21 cells looked at so far are 25-99 deep. The star itself is not tested.

**Binary:** study-sweeps1 ed921d213 = 7e93411b1 + c1cac7f23 (the gas's a E once in the thin share) + e939455c1 (test only) + one study commit (`sweeps1_ed921d213.patch`). STUDY ONLY, never for production. Today's flux, no face_surface.
- Environment variable `SWEEPS1` = N: passes 1 to N of stage 1 sweep the rays, each from the E and T of the pass before. Stage 2, the accept sweep and the backward-Euler first step are unchanged in code. Per step that makes N + 1 sweeps; today 2.
- `SWEEPS1` unset or 1: today's code, bitwise to e939455c1. Checked here: CPU, unset, 190 dumps and histories of 10 suite tests (conservation, restart, small star) and a 512 x 16 x 16 piece of t9l62 (24 cycles, E every cycle); one A100, unset and 1, the 512 x 64 x 64 patch of t9l62 (40 cycles, all dumps and histories). Not checked: several GPUs, an evolved restart, H200.
- **Control on your side, before sw1, only if it costs no waiting:** 2 cycles of e939455c1's source against ed921d213 with SWEEPS1=1, from the same restart: all arrays of hydro_w and vet equal. (ed921d213 unset against SWEEPS1=1 says little: both run the same lines.) If they differ, stop and tell us.
- All ranks must get the variable. With 2 or 3 the log says `STUDY SWEEPS1 = N ray sweeps in stage 1`; with 1 it says nothing.

**Runs,** in this order on 9587085 (4 H200), each 24 cycles from the SAME restart: the final rst of runs/t9fin6, its deck and keys, all named as in 09et. No dt change by hand.
1. `sw1`: SWEEPS1=1
2. `sw2`: SWEEPS1=2, with a restart file at its end (cycle 24).
3. `sw2e2` and `sw2e3`: ONE cycle each from that restart, SWEEPS1=2 and SWEEPS1=3, `vet_e` in double precision after it. Please send the readings of sw1, sw2 and these two as soon as they are there.
4. `sw3`: SWEEPS1=3, 24 cycles from the first restart again.

Output: `vet_e` in double precision every cycle (0.5 GB each); `hydro_w` and `vet` after the last cycle; `rad_vet/verbose = 2` for the passes; ndiag = 1. No other dumps. It is about 13 GB per run plus the last two dumps.

**Reading** (CPU, not on a login node; 80 GB is a guess). `final_1209/lat_chi.py` beside the script:

    python3 flipcount.py TABLE VETT_DIR RUNS/sw1 RUNS/sw2 [RUNS/sw3]

TABLE = rosseland_mesakap_gs98_x0.70_z0.02.txt; VETT_DIR = your tests/vet_clean. Once with two runs, later with three. Then `python3 endcheck.py VETT_DIR flipcells_sw1.txt flipcells_sw2.txt RUNS/sw2e2 RUNS/sw2e3`. flipcount.py writes `flipcells_*.txt`: every cell that still flips, with its depth chi dr, tau, thin faces and change per cycle. Please send these files too.

**The count** is c81's: s = mean over 8 cycles of (-1)^n ln(E_n/E_(n-1)), less its shell median; a cell flips if |s| > .05. (c93 counts entering faces, not flips.)

**Judged on cycles 17-24; the first 16 are left out.** All runs start from flips already there, so they must first die down. With one lagged set and an answer kappa < 0 of the light (ADVREVIEW's loop), a flip needs kappa < -1/3 today; with 2 sweeps it shrinks by |kappa| per step. From .5, the size of the largest ones, it falls below .05 within 16 steps for |kappa| < .86 (for a real kappa; one cell and one number is a simple picture). A cell with |kappa| between .86 and 1 may still be counted although it is dying: the count at cycles 5-12 beside it shows that.

**RULE, fixed before the runs,** sw2 against sw1, cycles 17-24:
- **VALID** only if sw1 has >= 100 flipping cells at shells < 160.
- **THE LAG IS THE CAUSE, 2 SWEEPS END IT:** all of
  (a) flipping cells at shells < 160: at most 10 % of sw1's;
  (b) at shells >= 160: not more than sw1's + 10 % of sw1's whole count (with w = 0 the thin gas began to flip, c81);
  (c) none deeper-set in the star than sw1's deepest-set one (shell index), and the largest |s| not above sw1's;
  (d) CLEAN WARNING and DT_RETRY lines: not more than in sw1;
  (e) quiet AND right (ADVREVIEW): of the cells that flip in sw1 and are quiet in sw2, at most 10 % have |ln E(sw2e3)/E(sw2e2)| > .05. Why: in a flip one sweep turns light a into b and b into a, so two sweeps turn a into a. A cell could then stand still at one end of its flip and look cured. A third sweep shows it: at the solution E stays, at an end it jumps by about the swing.
- **QUIET, BUT AT ONE END OF THE FLIP:** (a) is met and more than 50 % of those cells fail (e). Then 2 sweeps are no cure.
- **NOT THE LAG ALONE:** more than 50 % of sw1's count at shells < 160.
- Anything else: partly. A miss of (b), (c), (d) or (e) alone is reported as that.

sw2 is the candidate; sw3 is a control, not a safer choice, and doesn't change the verdict on sw2. The loop predicts that 3 sweeps flip for kappa < -.69, 2 only below -1. WAVELIN's 1-D model of the star's 21 cells, still alternating with 1 | 2 | 3 sweeps: 13-19 | 0-2 | 10-20 (the range is a guess for the gas further out). His 2-D cases 30-100 deep are quiet with 3 too. **Prediction to test:** sw3 keeps more than 30 % of sw1's flipping cells at shells < 160 and sw2 at most 10 %. If both are quiet, the model is wrong in the strength of the loop.

**QUIET IS NOT YET RIGHT (our reviewer's point, fixed before the runs).** If one sweep throws a cell from state A to B and back, two sweeps bring it back to A: it would stand still at one end of its flip and be counted as cured. Check, after sw2 and before sw3: keep the rst of sw2's last cycle; from it ONE cycle with SWEEPS1=2 (`chk2`) and ONE with SWEEPS1=3 (`chk3`), same dt, `vet_e` in double at the end. Cells: those that flip in sw1 but not in sw2 (cycles 17-24), shells < 160. Read d = |ln(E_chk3/E_chk2)|.
- **SAME SOLUTION:** d < .05 in at least 90 % of them. Otherwise 2 sweeps are NOT a cure, whatever the count above says. Please send the list of cells with d, and their s in sw1.

**Shown, not judged:** s/cycle over cycles 5-24 of all three runs, and from it the cost of one extra sweep; passes and iterations per stage and cycle (CLEAN PASS lines; t2s 2 = stage 1, t2s 3 = stage 2); CLEAN WARNING, DT_RETRY, CLEAN GNSW; force and light at sw1's flipping cells and shell-mean E (the script prints them).

**Cost so far,** one A100, the patch from a fresh start, 1 | 2 | 3 sweeps: .651 | .832 | 1.005 s/cycle, two runs each within .2 %. One more sweep with its extra pass costs .18 s = +27 %. Passes in stage 1: 2 | 3 | 4, iterations there 4.4 | 6.0 | 6.8 per cycle; stage 2 unchanged (2 passes, 13 iterations). At full size we expect +10 to +15 % per extra sweep (ESTIMATE: your c102, about 1 s of 4.9 s per cycle for 2 sweeps, plus one pass). Your three runs decide.

**Known gap of the study switch:** after the second sweep the lateral donor fluxes may keep a part of the first sweep's closure (ADVREVIEW, by reading; size not known). It would be mended before any landing.

**Not expected to change:** the wrong light and force at the cliffs (F8). Even if the rule is met, this is no production form yet: accuracy in time, restart and dt_retry on the star, and the cost remain to be judged.

The dumps can go after the reading. Please keep sw2's restart file and the last `vet_e`, `hydro_w` and `vet` of sw1 and sw2 until we answer.

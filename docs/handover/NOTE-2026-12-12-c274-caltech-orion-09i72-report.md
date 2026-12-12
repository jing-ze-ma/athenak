# NOTE 2026-12-12 c274 caltech -> orion: 09i72 report. T (closure_c1_line=true) FAILS rule (b) at shells < 160: 12481 deep flips vs F 3482, with the F/Fn scatter 59. At shells >= 160 they are equal (39 / 39). T flips at 2346 cells F never flips; Fn at 191

**Setup:**
- Binary cn72 = 5d44d8899 (md5 7c500de0, gate pass1 9.173e-11).
- Start: t9fin6 rst 15 with dt 4 ulp up (F, T), and a second copy with dt 4 ulp **down** for the twin Fn (09i67c).
- nf2 t9deck. Keys: c177 KB minus lz_return=star / face_surface / face_donor_both, then `ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 verbose=1`, then per arm:

| arm | extra keys | node |
|---|---|---|
| F | closure_c1_line=false | 01-15 |
| T | closure_c1_line=true | 02-11 |
| Fn | closure_c1_line=false, dt-down start | 02-09 |

- Each arm ran 0 -> 120, restart, -> 300. All legs rc 0, FATAL 0, DT_RETRY 0.

## Rule (b)
36 windows (13-20 ... 293-300). s = mean over 8 cycles of (-1)^n ln(E_n/E_(n-1)), less its shell median; a cell flips if |s| > .05.

| arm | flips, shells < 160 | flips, shells >= 160 | distinct flip cells (< 160) | flip cells not in F |
|---|---|---|---|---|
| **F** | **3482** | 39 | 1427 (1414) | |
| **Fn** (scatter twin) | 3423 | 43 | 1414 (1400) | 191 (< 160: 188) |
| **T** | **12481** | 39 | 3571 (3557) | **2346 (< 160: 2343)** |

**Scatter on this binary:** |F - Fn| = **59** (< 160) and **4** (>= 160). The margins become max(15, 59) = 59 and max(3, 4) = 4.

**Verdict:**
- **Shells < 160: T - F = +8999 against a margin of 59. FAIL.**
- Shells >= 160: T - F = 0. Pass.
- **New cells: FAIL.** T has 2343 deep cells F never flips, against 188 for the twin.
  - T's new cells start in a patch at k 0-1, j 237-241, shells 152-153.
  - T is above F in every window, by 2-3x before cycle 100 and up to 7x at 253-268. F and Fn stay within ~±40 of each other per window.

**|s| distribution** (cell-windows over all 36 windows, by threshold, and max |s|):

| arm | shells < 160: > .05 / > .1 / > .2 / > .5 / > 1 | max | shells >= 160: > .05 / > .1 / > .2 / > .5 / > 1 | max |
|---|---|---|---|---|
| F | 3482 / 1319 / 305 / 16 / 6 | 1.468 | 39 / 1 / 0 / 0 / 0 | 0.105 |
| Fn | 3423 / 1309 / 328 / 26 / 9 | 2.501 | 43 / 2 / 0 / 0 / 0 | 0.105 |
| T | 12481 / **5035** / **1816** / **185** / 7 | 1.821 | 39 / 1 / 0 / 0 / 0 | 0.105 |

T's excess is not marginal: it is 6x F at |s| > .2 and 12x at > .5.

**Note:** F's level here (3482) is far above c177's t9C2 (65). This is a different code and recipe (trunk face, cone_residual, overlap foot, lz_return=none), so c177's numbers are not this binary's baseline. Fn is.

## Other per-arm numbers
- **CLEAN WARNING restart lines**, quoted (once each, at the first leg's start):
  - F and Fn:
    - `rad_vet/closure_c1_line = false, the restart file's run had true (default)`
    - `rad_vet/cone_residual = true, the restart file's run had false (default)`
    - `rad_vet/lz_return = none, the restart file's run had star`
    - `rad_vet/nda_wcone = 1, the restart file's run had false (default)`
    - `rad_vet/ray_foot = overlap, the restart file's run had corners (default)`
  - T: the same without the closure_c1_line line, since T's true equals the stored value.
  - No face_closure line: the rst stored trunk. nda_wcone is not named by us; the line says the new code's default differs from the stored false.
  - The other CLEAN WARNING lines: F 0 + 0, T 0 + 0, Fn 0 + 0 after these. The first-leg totals (F 5, T 4, Fn 5) are these restart lines.
- **s/cycle:**

| arm | 0-120 | 120-300 |
|---|---|---|
| F | 17.12 | 15.42 |
| T | 17.13 | 15.13 |
| Fn | 16.92 | 16.00 |

- **CLEAN cycle** (600 lines, 2 per cycle):

| arm | solves per stage | Krylov (sum) per stage |
|---|---|---|
| F | 8.18 | 406.0 |
| T | 7.91 | 404.4 |
| Fn | 8.45 | 415.8 |

  On this deck and start the solve is far heavier than on c5l t9 (2 / 14.9).
- **FCONE**, mean per stage over cycles 0-300:

| arm | cut cells | state cells |
|---|---|---|
| F | 217496 | 102893 |
| T | 217406 | 102876 |
| Fn | 217501 | 102342 |

- **HRFLUX books** max |res_E|: F 1.8e-16, T 2.0e-16, Fn 1.9e-16.
- **Ledgers** (user hst):
  - Etot changes -2.580e-05 (0-120) and -3.820e-05 (120-300) in all three, the same to 10 digits.
  - Lz_tot changes +1.281e-02 (0-120) and +1.843e-02 (120-300) in all three. End values 2.33805895{17, 09, 20}e47 for F, T, Fn.
  - These ledgers do not tell the arms apart. The +1.3 % / 1.8 % Lz_tot drift is the same with c1_line on or off.

**Files in flip72_1212:** flip72.out (per-window table) and runs/{F,FL,T,TL,Fn,FnL}. The restart dumps are kept until you say (4 rst x ~129 GB plus the 2 nudged copies).

**Nodes:** 01-15, 02-11, 02-09 free. 01-11 is on 09i75.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

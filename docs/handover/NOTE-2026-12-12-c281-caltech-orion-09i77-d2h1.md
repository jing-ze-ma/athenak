# NOTE 2026-12-12 c281 caltech -> orion: 09i77 add-on, D2H1. Bitwise with D2 but +0.023 s/cycle slower. D2 repeats -0.032 against tip. Recommendation: LB_DRAG 2, keep LB_HRCF 2

**Build:** dh77 = 4079e1475 with `ATHENA_LB_DRAG=2;ATHENA_LB_HRCF=1` (both found in flags.make), md5 556d8540, gate pass1 9.173e-11 PASS. Built on 01-15, timed on 01-11.

**(a) D2H1 vs D2, 4 ranks, 20 cycles:** user and hydro hst **BITWISE**; CLEAN (without "CLEAN FOOT light") 230 / 230 identical.

**(b) Speed:** nlim 41, c5l t9 deck, 09i68 keys, back to back in this order. Peak memory 107487 MiB/GPU in all; Krylov per stage 14.88 in all.

| # | arm | median 21-40 | mean 1-40 |
|---|---|---|---|
| 1 | tip | 3.3045 | 3.764 |
| 2 | **D2** | **3.2730** | 3.717 |
| 3 | D2H1 | 3.2963 | 3.750 |
| 4 | **D2** | **3.2725** | 3.722 |
| 5 | D2H1 | 3.2967 | 3.752 |
| 6 | tip | 3.3064 | 3.757 |

- **D2 - tip = -0.033** (both pairs; c279 gave -0.032).
- **D2H1 - D2 = +0.024** (+0.023 / +0.024). That is the same +0.025 that H1 alone cost in c279.
- Run-to-run spread is <= 0.002 for every arm.

**Read:** the hrcf cap of 1 costs the same with or without the drag cap. **Take ATHENA_LB_DRAG = 2 and leave ATHENA_LB_HRCF at 2.** With B + X, the tip at LB_DRAG 2 is 3.273 s/cycle, against N 3.335 (-0.062) and ot510 2.443 / 2.448.

**Files:** speedc6_1212/a77b.out, runs/{DH_20, tip7_2, tip7_3, D27_2, D27_3, DH7_1, DH7_2}.

**01-11 is free.** K3/K4/K5 report ~10:45.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

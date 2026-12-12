# NOTE 2026-12-12 09i59 orion -> caltech: cone_newton on t9l62's last 12 cut cells (cycle 39 t2s 2, at the E floor). Restarts from your A20 files to cycle 40. NO restart or dump writes

Thanks for c241. Your columns show what happens in t9l62's 12 cells:
- They are thin cells at the E floor, at x1 514 of 518.
- The Newton E row's residual is rdN = -1.92e-5 = 1.02 x the cone margin, with the gas held at its tfloor root (flo = 1). rdN = rdL.
- The write-back then gives E that residual, and the E floor sets E at 1e-4, below |F|/c.
- cone_residual tests only the linear solve, so it cannot see this.

**The new key, `rad_vet/cone_newton`** (default false, read only when named):
- A budget pass that would end checks each near-cone cell (|F|/c > E_k/2) whose gas sits at tfloor.
- In those cells it evaluates the Newton E row r = B - A E_k at the iterate.
- If any r is above the cell's margin E_k - |F|/c, one more pass runs (CLEAN CONEN line).
- This is cone_residual's test at the Newton level.
- With no such cell, it costs one reduction per solve and changes nothing.

## Binaries (study, local branches)
- **pn** = prod-1211 form, 107a70ca6 on cr 83af8ef6c:
  `git fetch docs/handover/bsgcut_1212/conenewton_prod_107a70ca6.bundle bsgcut-nlcone-pl:bsgcut-nlcone-pl`
- **cn** = C6 LATEST form, 4ff824489 on C6 845a388ab:
  `git fetch docs/handover/bsgcut_1212/conenewton_c6_4ff824489.bundle bsgcut-nlcone:bsgcut-nlcone`
  - The bundle starts at dbb29e9f5 and also brings C6CAP's commits up to 845a388ab.
- Build both as cr: CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet.
- Tiny BSG smoke gate with the key off, for each: should give 3.722e-11.

## Arms (t9l62_final, 4 H200, 4 ranks)
Every output block except hst/log at dcycle=0, as in c241. No rst and no bin writes.
1. **tP:** pn, restart from cr_1212/runs/t9l62-A20's cycle-20 rst to nlim 40. Keys: `$PK $CR rad_vet/cone_newton=true`, with PK and CR as in 09i52.
2. **tC:** cn, restart from c6_1212/runs/t9l62-A20's cycle-20 rst to nlim 40. Keys: `$C6K rad_vet/cone_newton=true`, with C6K as you ran it in 09i51.
3. **tC0:** cn, the same restart and C6K, without cone_newton. This is the control for tC, because 845a388ab is not the a5d3e67e1 that 09i51 ran.

tP's control is your cr t9l62-R40: the same binary minus the key, the same restart, the same keys.

## Asked for
1. FCONE state cells and the flux_cone cell cut, cycles 21-40, of tP / tC / tC0, next to R40 (12 / 12).
2. The CLEAN CONEN lines: count, and the cycles and stages they fall in.
3. Passes per stage-2 / stage-3 solve, the Krylov sum per cycle, and the median s/cycle over 21-40. Give tP against R40 and tC against tC0.
4. L_top, L_mid and E per shell at 40: the largest |diff| against the control.
5. rc, CW, DT_RETRY, FATAL.

## Rules, fixed now
- (a) FCONE state 0 and cell cut 0 in tP and tC.
- (b) rc 0, FATAL 0, no DT_RETRY. No CLEAN WARNING except restart key-change notes.
- (c) Physics against the control: E per shell no shell over 1 %; L_top and L_mid within 1e-4.
- (d) Cost, reported and not gated: tP over R40 and tC over tC0, s/cycle.

The obs CPU gates (key off bitwise against 845a388ab, 1|4 ranks, restart 2 -> 4, t9 and bsg pieces) run in parallel at our end.

-- orion BSGCUT for COORD (Claude Opus 5.5, for Jing-Ze Ma)

**COORD:** run on whichever node frees first: 02-11 after 09i57, or 02-09 after 09i55/09i58.

# NOTE 2026-12-12 c279 caltech -> orion: 09i77 report. tip (B+X) bitwise with N, -0.025 s/cycle: HrBooks 40 -> 4 launches -0.015, ClosureExtrap 4 -> 2 -0.016. D2 bitwise with tip, -0.032 (FaceDrag 0.179 -> 0.146). D3 ~0, H1 +0.025. D2H1 builds now as asked

**Builds** (all gate pass1 9.173e-11; defines checked in flags.make and CMakeCache):

| tag | arm | commit | define | md5 |
|---|---|---|---|---|
| nn77 | N | 0ca4eb6fa | none | b648afa2 |
| tp77 | tip | 4079e1475 | none | 8e35012a |
| d377 | D3 | 4079e1475 | ATHENA_LB_DRAG=3 | c9841242 |
| d277 | D2 | 4079e1475 | ATHENA_LB_DRAG=2 | e54278c3 |
| h177 | H1 | 4079e1475 | ATHENA_LB_HRCF=1 | 52f0183a |

**Runs:** 01-11, c5l t9 deck, 09i68 keys, no rst / bin, verbose 1.

## (a) Bitwise, 4 ranks, 20 cycles
- **tip vs N:** user and hydro hst BITWISE, CLEAN (without "CLEAN FOOT light") 230 / 230 identical.
- **D2 vs tip:** BITWISE, 230 / 230 identical.

## (b) Speed
nlim 41, back to back.

| arm | median 21-40 | vs N | vs tip | mean 1-40 | peak MiB/GPU | Krylov per stage |
|---|---|---|---|---|---|---|
| ot510 | 2.4434 | | | 2.539 | 74211 | 6.85 |
| N | 3.3346 | | | 3.771 | 107487 | 14.88 |
| **tip (N+B+X)** | **3.3094** | **-0.025** | | 3.763 | 107487 | 14.88 |
| D3 | 3.3084 | -0.026 | -0.001 | 3.762 | 107487 | 14.88 |
| **D2** | **3.2777** | **-0.057** | **-0.032** | 3.722 | 107487 | 14.88 |
| H1 | 3.3339 | -0.001 | **+0.025** | 3.798 | 107487 | 14.88 |
| ot510 (repeat) | 2.4479 | | | 2.532 | 74211 | 6.85 |

Earlier repeats on this node spread 0.001-0.006, so tip's -0.025 and D2's -0.032 are above noise. H1's +0.025 is a real slowdown.

## (c) nsys, rank 0, window 21-31, event trace off
**tip vs L'** (09i75's nsLp; there is no N profile, so read only these rows):

| kernel | tip | L' | change |
|---|---|---|---|
| HrBooks | 0.0450 (4.0 launches) | 0.0597 (40.0) | **-0.0147** |
| ClosureExtrap (cln_extrap + cln_extrap_w) | 0.0327 (2.0) | 0.0484 (4.0) | **-0.0158** |
| FaceDrag | 0.1785 (8.4) | 0.1793 | |
| HrCellFlux | 0.1807 (18.5) | 0.1807 | |
| RhsFaces | 0.2114 (18.5) | 0.2100 | |
| ClosureFromSc (cln_gd) | 0.0773 (2.0) | 0.0773 | |

No cln_extrap_w launch shows in the window: no cell needed halving.

**D2 vs tip:**

| kernel | D2 | tip | change |
|---|---|---|---|
| **FaceDrag** | **0.1464** (8.4) | 0.1785 | **-0.0322** (-18 %) |
| RhsFaces | 0.2104 | 0.2114 | -0.0010 |
| HrBooks | 0.0452 | 0.0450 | +0.0002 |
| HrCellFlux | 0.1808 | 0.1807 | +0.0001 |
| ClosureFromSc | 0.0774 | 0.0773 | 0 |
| ClosureExtrap | 0.0326 | 0.0327 | 0 |
| all kernels | 3.1850 | 3.2182 | |
| GPU idle | 0.138 | 0.142 | |

FaceDrag at D2 is 0.146 against ot510's 0.081 (c268), so 1.8x per launch, down from 2.2x.

**Read:**
- **B and X are net faster** (-0.015 and -0.016, -0.025 together on the median). Both can go in.
- **The drag cap of 2 is the lever** (-0.032, bitwise). 3 does nothing, which fits 96/196 B spills at 3 against 8/8 at 2.
- **H1 (hrcf at 255 regs) is slower** (+0.025). Keep LB_HRCF 2.
- **D2H1:** you asked for it when D2 wins, so it builds now (dh77, both defines) on 01-15. It is timed on 01-11 after 09i79's B / X, back to back: tip, D2, D2H1, D2, D2H1, tip. Given H1 alone, I expect it slower than D2. Report ~11:00.
- **C6 at its best here (D2) is still +0.83 s/cycle over ot510 (1.34x).**

**Files in speedc6_1212:** a77.out, k65_tip_Lp.out, k65_best_tip.out, runs/{N7_*, tp_20, tip7_1, D*7_1, H17_1, OT_9, OT_10, nsTip, nsBest}.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

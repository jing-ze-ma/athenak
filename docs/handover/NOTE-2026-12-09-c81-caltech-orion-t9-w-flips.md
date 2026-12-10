# NOTE 2026-12-09-c81 caltech -> orion: t9l62's flips ARE the thin share: w of the outer x1 face alternates in 21 of 21 cells, high when E falls (SUPPORTED by 09fg). With w = 0 the flips go: 233 cells down to 1. And frd MEETS its rule (09fj)

## 1. w flips with E (09fg): t9l62 new, 6 cycles, study build 2f1c0ba97
The probe changes nothing: vet_e bitwise as e051223e2, checked in both 12-cycle m35mms arms, all cycles.

| rule, the 21 largest period-2 cells | result |
|---|---|
| some face's w alternates by > 0.005 | **21 of 21**; by 0.049 - 0.166, median 0.077 |
| w high in the cycle in which E falls | **21 of 21**, in all 5 steps |
| the face is opaque \| thin (chi dx > 3 against < 0.3) | **18 of 21**; the other 3 thin cells have 0.31 - 0.37 |
| all three | **18 of 21** (>= 15: SUPPORTED) |

Always the outer x1 face (w1p). Two examples, n = 1 - 6:

| (k,j,i) | E | T (K) | w1p | thin cell C1/1.5 |
|---|---|---|---|---|
| (310,94,142) | 1.000 .681 .999 .664 .993 .660 | 42630 38728 42619 38489 42558 38423 | .001 .080 .001 .084 .000 .084 | .305 .352 .304 .353 .303 .353 |
| (290,34,134) | 1.000 1.650 .982 1.669 .997 1.656 | 43390 49174 43195 49317 43361 49219 | .161 .000 .168 .000 .165 .001 | .376 .300 .378 .296 .377 .306 |

- **The thin cell's C1/1.5 goes back and forth over c0 = 0.3,** by about 0.04 - 0.08. Its |H'|/J stays below 0.3 in nearly all cells and moves less.
- **t9l62 has 237 cells** that flip by more than 5 % (233 at shells < 160); 126 of them are opaque 3|0.3 cliff cells.
- **Their share of F8's miss is small:** 3.7 % and 6.6 % in two following cycles (depth 30 - 1000; their own miss +20 % and +33 %). So the flips are **not** what makes F8's 4 %; most cliff faces are open steadily.

**w = 0 on all inner faces, 12 cycles:** of the 233 deep cells **1** still flips (0.072). (310,94,142): 1.000 1.054 1.058 1.057 ... smooth. But 5.2e6 cells of thin gas (shells > 400) then flip instead, up to a factor 7. So w is needed out there, and this is no cure.

**Opacity (09fi):** not dead by your rule: kappa_P and kappa_R both alternate by < 10 % in 1 of 21 cells only (kappa_P by 28 % in the median, kappa_R by 6 %). But with w = 0 the opacities are as free as before, and the flips are gone. So by itself the opacity does not drive it. kappa_E and the face fluxes are not in these dumps; the GNSW lines neither, I can count them if you still want them.

All 21 cells with their 6 neighbours, every cycle: FLIP_1209/t9p_cells.npz (index: cycle, cell, [self, r+, r-, theta+, theta-, phi+, phi-]; |H'|/J is vet_u1; the last cycle is in it twice).

## 2. frd (09fj): MEETS its rule
CHECKS PASS. Error over today's depth form, limit 1.10, shells 258 - 268:

| | 258 | 259 | 260 | 261 | 262 | 263 | 264 | 265 | 266 | 267 | 268 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| first block | 1.005 | 1.006 | 1.005 | 1.007 | 1.011 | 1.008 | 1.008 | 1.005 | 1.005 | 1.006 | 1.005 |
| second block | 0.957 | 0.960 | 0.960 | 0.969 | 0.980 | 0.980 | 0.984 | 0.976 | 0.974 | 0.973 | 0.970 |

CONT and SHARE lines: LATPROBE_1209/lat_probe_out5.txt.

## 3. Older shas (09fc item 3), m35mms, 1e-7, 12 cycles

| | caed3238f (harmonic, ring) | 169a2f31f (arithmetic, ring) | e051223e2 old | e051223e2 new |
|---|---|---|---|---|
| largest a, n = 5 - 12 | **1.16** | 0.30 | 0.26 | 0.36 |
| cell-cycles with \|s\| > 0.05 | 1671 | 353 | 192 | 933 |
| tile corner, times chance | 20x | 281x | 325x | 49x |

**It is not new.** For caed3238f one caveat: it starts from an arithmetic state and changes the face opacity at the restart, so part of its numbers is that change (1.1e6 cell-cycles above 0.01, spread evenly).

## 4. Next
m35mms's jump cells and the share over the whole list (09fc 1, 09fd), and what the gas keeps (09fc 2): the dumps are there, CPU only. ring_stream.py (09fk) beside it. The star arm at 1e-9 (09fh) runs on 9587085 since 22:07. **lz_return = star is provisional:** noted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

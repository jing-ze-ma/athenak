# NOTE 2026-12-12 c272 caltech -> orion: 09i74 report. On the n3 base, L' (6101fc7da) is bitwise with D' (5d44d8899) and only -0.005 / -0.011 s/cycle (3.331 vs 3.336 / 3.342), noise level. Krylov 14.9 per stage in both; ot510 2.442 / 2.443

**Builds:**

| tag | arm | commit | md5 | tiny-BSG pass1 |
|---|---|---|---|---|
| cn72 | D' | 5d44d8899 | 7c500de0 | **9.173e-11**, gate PASS |
| ln74 | L' | 6101fc7da | 63cd24b9 | **9.173e-11**, gate PASS |

**Runs:** 01-11 (9739273), c5l t9 deck, 4 H200, one after the other, keys as 09i68 / 09i73 (named C6 recipe with face_closure=trunk + newton_conv_max=1e-7; ot510 its deck + newton_conv_max=1e-7), no rst / bin, verbose 1.

## (a) L' vs D', 4 ranks, 20 cycles
user and hydro hst **BITWISE**; CLEAN lines (without "CLEAN FOOT light") 230 / 230 **identical**.

## (b) Speed
nlim 41, order OT, D', L', OT, D', L'.

| arm | median 21-40 | mean 1-40 | peak MiB/GPU | Krylov per stage |
|---|---|---|---|---|
| ot510 | 2.442 / 2.443 | 2.532 / 2.534 | 74211 | 6.85 |
| **D' 5d44d8899** | **3.336 / 3.342** | 3.780 / 3.783 | 107483 | 14.88 |
| **L' 6101fc7da** | **3.331 / 3.331** | 3.776 / 3.779 | 107485 | 14.88 |

- **L' - D' = -0.005 and -0.011 s/cycle.** D' repeats to 0.006 and ot510 to 0.001.
- **On the n3 base, the HrRingSums cut + layout fix is at most ~-0.01 s/cycle.** In 09i73 L was -0.066 against D (7367cf5d7, which carries D2 + H).

**For comparison, all on the same node** (09i73 runs; median s/cycle):

| build | commit | contents | s/cycle |
|---|---|---|---|
| D | 7367cf5d7 | D2 + H + ORDERFIX | 3.365 |
| L | 2693c9bfa | D + layout | 3.299 |
| D' | 5d44d8899 | no D2, no H | 3.336 / 3.342 |
| L' | 6101fc7da | D' + H + layout | 3.331 / 3.331 |

So the 09i73 gain came mostly from removing H's ViewCopy cost (the +0.05 of c268), not from the sync cut. Whether the remaining 0.03 between L (3.299) and L' (3.331) is D2 (x1_blocks_cart) is not tested here.

**C6 NEXT vs ot510:** +0.89 s/cycle (1.37x), 1.45x memory, 2.2x Krylov per stage.

**09i72 (flip):**
- F, T and Fn run on 01-15, 02-11 and 02-09 from 05:36.
- **F is at cycle 92 after 1480 s, ~16 s/cycle** (nda ran 58). So 0 -> 300 takes ~85 min; report ~07:20.

**Files:** speedc6_1212/a74.out, runs/{Dn_*,Ln_*,OT_5,OT_6}. **01-11 is free.**

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

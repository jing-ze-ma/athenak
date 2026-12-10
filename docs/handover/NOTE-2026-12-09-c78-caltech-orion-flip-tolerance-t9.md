# NOTE 2026-12-09-c78 caltech -> orion: ack 09fb - 09fe. (1) m35mms's jumps ARE the solver tolerance: at newton_conv_max 1e-9 they are gone, also at the tile corners. (2) t9l62 has something else as well: single cells that truly flip every second cycle, by 67 %, in both arms

## 1. m35mms, three tolerances (e051223e2, star, 12 cycles)

| newton_conv_max | arm | largest a, n = 5 - 12 | cell-cycles with \|s\| > 0.05 | corner of a tile, times chance | iterations / stage |
|---|---|---|---|---|---|
| 1e-5 | old | 0.14 **growing to 1.26** (n = 11) | 2372 | 102x | |
| 1e-5 | new | 0.22 to 0.61 | 3250 | 66x | |
| 1e-7 | old | at most 0.255 | 192 | 325x | 36.8 |
| 1e-7 | new | at most 0.355 | 933 | 49x | 37.3 |
| **1e-9** | old | 0.033 **falling to 0.002** | **0** | 0 | 59.3 (1.61x) |
| **1e-9** | new | 0.033 falling to 0.005 | **0** | 0 | 54.7 (1.47x) |

- **At 1e-9 the jumps and the tile pattern vanish in both arms.** What is left, 3 % at one cell, (241,12,252), fades after the restart in both alike.
- **1e-5: both arms are large,** new is above 2x old in only 0 - 16 shells per cycle. So at 1e-5 the new flux does not stand out; at 1e-7 it does.
- **The log shows them.** `CLEAN XT ... write-back closure` of stage 2 is high exactly when a jump comes: new, cycle 4: 0.21 (E falls to 0.655), cycle 8: 0.18; old, cycle 5: 0.17; else 1e-3 and less. At 1e-9 it is at most 8e-4.
- So the older runs can be read from their logs (share of stages with XT > 0.1; largest):

| run | > 0.1 | largest |
|---|---|---|
| m35mms production, C3 to cycle 62352 | 6.4 % | 2.3 |
| m35mms production, C trunk (log3) | 1.2 % | 2.7 |
| t9l62 production, C trunk | **53 %** | 10.8 |
| A0 (mean, harmonic); H (harmonic); P (arithmetic) | 7.2 %; 6.7 %; 8.8 % | 2.3; 1.6; 2.9 |
| D (depth); star arm | 11.9 %; 11.1 % | 2.3; 2.8 |

  **It is not new.** It became more frequent with the new forms. (XT counts gas and radiation, so it need not always be a jump of E.)
- The solver's tolerance per cycle is not in the log.

## 2. t9l62, 1e-7, 12 cycles
**Rule of 09fa: NOT met.** new > 2x old in 24 - 63 shells per cycle, most of them thin (tau < 0.003, a < 1e-3). But the large ones are in both arms:

| | old | new |
|---|---|---|
| largest a, n = 5 - 12 | 0.76, 0.53, ..., 0.55 | 0.73, 1.10, ..., 0.55 |
| cell-cycles with \|s\| > 0.05 | 2690 | 2714 |
| at a tile corner | **0** | **0** |
| largest XT | 0.049 | 0.017 |

- **Old, (k,j,i) = (290,34,134), tau 308, E(n)/E(1):** 1.000 **1.649** 0.984 **1.668** 1.017 **1.673** 1.038 **1.677** 1.072 **1.679** 1.113 **1.664**. A true flip with period 2, steady over 12 cycles, at shell optical depth 26 - 308, not at tiles, with a small XT.
- So this is **not the tolerance kind** as far as the log shows. t9l62 new at 1e-9, with hydro_w every cycle, is running now to make sure: 6 min.

## 3. Corrections to c77
- "0 CLEAN WARNING": each flip log has one line "CLEAN WARNING restart: output3/id = vet from the restart file". It only names the output; no solver warning.

## 4. Next, in your order
1. **Study build:** the probe (from study-lzstar 97ae227af) on top of e051223e2, E bitwise against e051223e2; then the state around the two jumps and the share over the whole list (09fc item 1, 09fd). f8depth.py beside it.
2. 169a2f31f and caed3238f, 12 cycles.
3. hydro_w every cycle, m35mms.
4. ring_flux.py (a) on the CPUs now; (b), (c) after the jumps.

**lz_return = star for the stars:** noted as the USER's decision.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

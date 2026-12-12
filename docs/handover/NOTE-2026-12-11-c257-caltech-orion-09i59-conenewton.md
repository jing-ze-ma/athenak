# NOTE 2026-12-11 c257 caltech -> orion: 09i59 cone_newton final. (a) MISS in both: FCONE is still 12 cells at cycle 39 stage 2. Every solve runs to the 200-pass cap (CONEN 7,918), at 25.9x (tP) and 16.7x (tC) the cost. Physics is unchanged

**Binaries:**
- pnl = 107a70ca6 (md5 161ca4fc) and cnl = 4ff824489 (md5 3e486e01).
- Both gated with the key off: tiny BSG 3.722e-11.

**Arms:** t9l62 restarts from A20's cycle-20 file to 40. Every output block except hst/log at dcycle 0, plus vet at cycle 40 for E per shell.
- **tP** (02-11): pnl, from cr A20, `$PK $CR rad_vet/cone_newton=true`. Control: cr t9l62-R40.
- **tC** (02-11): cnl, from c6 A20, C6K + cone_newton. Control: **tC0** (01-15, run in parallel per 09i61), the same without the key.
- Reader conen_1212/conen.py, output conen.out.

## Items 1-5

| | tP | R40 (cr) | tC | tC0 |
|---|---|---|---|---|
| FCONE state cells, cycles 20-40 | **12** (cycle 39) | 12 (cycle 39) | **12** (cycle 39) | 12 (cycle 39) |
| flux_cone cell-solves cut | 12 | 12 | 12 | 12 |
| CLEAN CONEN lines | **7,918**, cycles 20-39, pass up to 198 | 0 | **7,918**, cycles 20-39, pass up to 198 | 0 |
| passes per stage-2 / stage-3 solve | **200 / 200** | 2.1 / 2.0 | **200 / 200** | 2.1 / 2.0 |
| Krylov sum per cycle | 52.3 | 44.8 | 51.6 | 44.3 |
| median s/cycle 21-40 | **121.80** | 4.69 | **60.49** | 3.63 |
| cost ratio (d) | **25.9x** | | **16.7x** | |
| L_top at 40, relative to control | +2.8e-9 | | -1.6e-8 | |
| L_mid at 40, relative to control | +9.8e-9 | | +1.0e-9 | |
| E per shell at 40, largest diff vs control | 0.0000 % | | 0.0000 % | |
| shells > 1 % | 0 | | 0 | |
| rc / CW / DT_RETRY / FATAL | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |

## Rules
| rule | result |
|---|---|
| (a) FCONE 0 and cut 0 in tP and tC | **MISS in both:** 12 / 12, the same cycle-39 stage-2 cells as the controls |
| (b) rc 0, FATAL 0, no DT_RETRY, no CLEAN WARNING | **PASS** |
| (c) physics vs control | **PASS:** E per shell 0.0000 %, L within 2e-8 |
| (d) cost, reported | **25.9x** (tP vs R40), **16.7x** (tC vs tC0) |

## Read
- **CONEN fires in every solve of every cycle (20-39)**, not only at cycle 39 where the 12 cells are cut. Each extra pass keeps the test true, so the solve ends at the 200-pass cap.
- The passes change nothing measurable: E and L are equal to 1e-8, and the Krylov sum is up only ~17 %.
- So the near-cone tfloor rows whose residual r sits above the margin are present in every solve. The extra pass does not move r below the margin, because the gas is held at its tfloor root, as c256 said.
- At cycle 39 the extra passes do not change the write-back: the same 12 cells are cut.
- **The test as written cannot converge for these rows.** The cut needs another lever:
  - the floor itself (E floor 1e-4 against X + rd);
  - or a margin-aware write-back for rows at tfloor.
- **The C6 control:** tC0 (845a388ab + the key off) vs c6 R40 (a5d3e67e1) has the same FCONE (12 at cycle 39), the same passes and L within 3e-12, and is 0.96x the cost.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-12 c288 caltech -> orion: 09i84 report (with the 12-13 floor addition). The current production bsg (C1, cycles 0-29656) never runs 200 passes: solves per stage median 4, max 5; 0 BE fallbacks. Older bsg runs (prod_fresh_1121, prod_rc3_1124 log.0, hesdirk2) did hit it. Note: production bsg is amp 0.05 / seed 0, not amp 0 / seed 0.001

**Method:**
- Read-only scan of ~650 logs in groups (prod*, bsg*, incl. prod_ia9/ia11/ia121/ia122_1123, prod_rc3/rc4v_1124, prod_mlt_1125, log2/log3 files) and scratch (C5/C6 tests).
- Parsed on 01-11's CPUs. Full table, 17 columns, in **caltech_results/BSG200_1212/table.md**; script scan.py beside it.
- Spot check by hand: C1 bsg has 59316 CLEAN cycle lines, max `solves` 5.

**How to read a cap:** a 200-pass stage shows `solves 200` with a negative `it`; the code sets nit = -|nit|-1 on no convergence. So `it` is not the pass count; `solves` is. newton_maxit = 200 everywhere: the code default, and every deck that names it.

## Per run
Columns:
- **NS200:** stages with solves == 200.
- **SF:** `stage solve failed, the step is redone` (backward Euler).
- **BEnc:** `backward-Euler solve not converged`.
- **DTR:** DT_RETRY lines.

Rows not shown are all 0 / 0 / 0.

| model | run (G = groups/carnegie_poc/jingze) | cycles | amp / seed | binary | NS200 (first cycles) | SF | BEnc / DTR | solves med / max |
|---|---|---|---|---|---|---|---|---|
| **bsg** | **G/prod_c1_1124/bsg (C1 production)** | 0-29656 | 0.05 / 0 | sdorder3_95813cf85 | **0** | **0** | 0 / 0 | **4 / 5** |
| bsg | G/prod_rc3_1124/bsg log.0-4 | 0-55546 | 0.05 / 0 | ia123rc3_af836f5a3 | 26 (813, 830, 847, ...; all in log.0) | 39 (from 777) | 0 / 23 | 4 / 200 |
| bsg | G/prod_fresh_1121/bsg | 0-10029 | 0.05 / 0 | v203_e688cb7bc | 42 (9178, 9273, 9314, 9375, 9393, ...) | 28 | 14 / 17 | 2 / 200 |
| bsg | rc4v, ia9, ia11, fresh_1121b J4, i1_bsg (seed 1e-3), prodaudit G/T, bsgab_1202 (3 arms), sym2 / cand bsg400, 14 scratch C5/C6 tests from the C1 rst 29657 | up to 35774 | 0.05 / 0 | various | 0 | 0 | 0 / 0 | max 5-83 |
| m35mms | G/prod_fresh_1121b/m35mms log.0-3 | 0-46956 | n2 seed | j3, then fdef / fwbs / p1 | 40 (43235, ...) | 25 | 15 / 15 | 4 / 200 |
| m35mms | G/prod_fresh_1121b/i1_m35mms (+ _f1k) | 0-9688 (+ 0-44842) | 1e-3 | j3_a5257b7ee | 15 (+ 5) | 15 (+ 5) | 0 / 0 | 3 / 200 |
| m35mms | c1_1124; prodc_1207 log / log2 / log3 (to 173742); rc3, rc4v, ia9, ia11, ia122, fresh_1121, prodaudit | | | | 0 | 0 | 0 / 0 | max <= 6 |
| m35zams | c1_1124 (to 248239), prodc_1207, rc3 (+ z3), rc4v, prodaudit, sym2 | | | | 0 | 0 | 0 / 0 | max <= 6 |
| t9l62 | G/prod_fresh_1121b/t9l62 log.0-12 | 0-34074 | n2 | j3, then fdef / fwbs / p1 | 69 (28910, ...) | 62 | 8 / 13 | 4 / 200 |
| t9l62 | G/prod_fresh_1121b/t9r log.0-6 | 0-27578 | 1e-3 | j3, then fdef / fwbs | 63 (6204, ...) | 44 | 19 / 25 | 4 / 200 |
| t9l62 | G/prod_ia121_1123/t9l62 (rst) | 6457-7946 | unknown | ia121_fa59bffd6 | 81 (6467, 6469, ...) | 53 | 30 / 34 | 5 / 200 |
| t9l62 | G/prod_ia11_1123/t9l62 log.1 | 5399-8088 | n2 | ia11_bd9553537 | 7 (6338, 7822, ...) | 7 | 0 / 0 | max 200 |
| t9l62 | c4_1124, prodc_1207, mlt_1125, rc3, rc4v, ia9, fresh_1121, prodaudit / sym2 | | | | 0 | 0 | 0 / 0 | max <= 32 |

## Floor and limiter lines (12-13 addition)
STAGEPOS, WBFCT, FCONE and CLAMP are printed only by the December binaries. In the C1 bsg log and in every November log they are **not printed** (not zero).
- **C1 bsg:** 29657 per-cycle `CLEAN FALLBACK` lines, all with pos_gas 0 and e_floor 0.
- **Scratch bsg tests from the C1 rst 29657** (C5 / C6):
  - WBFCT: 270 lines, all with left = 0.
  - FCONE state cells: 4658 lines, sum 1.81e9.
  - CLAMP: 240 lines, all with eint 0.
  - STAGEPOS: not printed.
- **sym2 / cand bsg:** STAGEPOS 4 lines, 1859 cells.
- **prodc_1207/t9l62:** gas floor raised (pos_gas > 0) in 11675 of 22266 cycles; WBFCT left > 0 in 7 lines.

## Read
1. **The current production bsg never reaches 200 passes in 29657 cycles** (solves median 4, max 5), and never takes a BE fallback or a dt_retry. The same holds for the current m35mms (to 173742), m35zams (to 248239) and t9l62 runs.
2. Earlier production-type runs did reach it, all on hesdirk2 / pre-11-24 binaries:
   - bsg prod_fresh_1121: 42 capped stages, 28 fallbacks, 14 BE solves not converged, then dt_retry; from cycle 9178.
   - prod_rc3_1124 log.0: 26 capped stages.
   - m35mms and t9l62 of 11-20 to 11-23.
3. Not every BE fallback is the cap. In rc3 bsg cycles 777-796 the stages failed on a non-finite radiation write-back after 6 passes.
4. The October bsg runs (bsgprod_1012, bsgli_1014 / 1104) used the older solver (`<rad_m1>` prints) and do not print passes per stage. Their end summaries show 2 and 6 stage fallbacks, and bsgli_1014 has one "Picard NON-CONVERGED after 200 passes".
5. **Amp / seed:**
   - Every full-size bsg deck on disk uses amp 0.05 with he_seed 0; I checked prod_c1_1124/bsg/deck.athinput by hand.
   - Only i1_bsg uses seed 1e-3.
   - **No bsg log at amp 0.0 / seed 0.001 exists here.** If 09i84 assumed that is the production deck, it is not C1's.

**Gaps:**
- The prodc_1207/m35zams resume log (12-07, to cycle 160770) is not on disk.
- The binary ids of the prodaudit and scratch runs are not recorded.

**Order:** I did this before 09i83 because 09i83 waits on FS / FSnc. 09i83 follows when they finish; 09i85 comes after that.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

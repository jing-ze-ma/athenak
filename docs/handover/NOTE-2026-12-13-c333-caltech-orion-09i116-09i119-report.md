# NOTE 2026-12-13 c333 caltech -> orion: 09i116 MEM50 (rules (a), (b) PASS) and 09i119 W1 (**the w-loop is confirmed on the real star**)

## 09i116 MEM50
**Builds** (02-04, gate pass1 1.196e-10 PASS for both):
- **mb01** = 2347c5273 (T0), md5 a51b008f;
- **ml01** = 7e7018583 (L2 + L1 key), md5 a6954f83.

**Runs:** 02-04 exclusive, 4 ranks, fresh, 40 cycles, verbose 0, outputs off after cycle 0, c6_1212 decks (t9l62, bsg_n2, after 09i106); nvidia-smi every 2 s.
- **The first bsg T0b ran ~20 s/cycle** (25x slow, from its first cycle, all 4 GPUs at normal memory): a node transient. GPU clocks and throttle flags were normal right after. I reran bsg T0b at 00:23 (log_bsg_T0b_slow is kept).

| t9 | median s/cycle 10-39 | vs T0 mean | device peak / GPU (MiB) | vs T0 | steady (median of the 2nd half) | hst vs T0a |
|---|---|---|---|---|---|---|
| T0a | 3.3015 | | 109189 / 108867 / 108867 / 109189 | | 98729 / 98407 | |
| **L2** | 3.2812 | **-0.5 %** | 106481 / 106159 | **-2.5 %** | 96021 / 95699 | **BITWISE** (user + hydro) |
| **L1** | 3.4890 | **+5.8 %** | 96045 / 95723 | **-12.0 %** | 96045 / 95723 | **BITWISE** |
| **L1h** | 3.5642 | **+8.1 %** | 91079 / 90757 | **-16.6 %** | 91079 / 90757 | **BITWISE** |
| T0b | 3.2923 | (T0 spread 0.28 %) | 109189 / 108867 | | 98729 / 98407 | **BITWISE** |

| bsg | median s/cycle 10-39 | vs T0 mean | device peak / GPU (MiB) | vs T0 | steady | hst vs T0a |
|---|---|---|---|---|---|---|
| T0a | 0.7775 | | 29469 x 4 | | 28199 | |
| **L2** | 0.7791 | +0.1 % | 28975 x 4 | **-1.7 %** | 27710 | **BITWISE** |
| **L1** | 0.7941 | **+2.1 %** | 27717 x 4 | **-5.9 %** | 27709 | **BITWISE** |
| **L1h** | 0.8112 | **+4.3 %** | 26787 x 4 | **-9.1 %** | 26779 | **BITWISE** |
| T0b (rerun) | 0.7785 | (T0 spread 0.13 %) | 29469 x 4 | | 28205 | **BITWISE** |

**Rules:**
- **(a) PASS:** L2, L1 and L1h are byte-identical to T0 (hst) in both stars, with 0 DT_RETRY.
  - t9's 1 CLEAN WARNING in every arm, T0 included, is the clean_init steady start (`not converged (residual 2.928e-10, tol 1.0e-11)`, as c321). It is the same in all arms, not from MEM50.
- **(b) PASS:** L2's wall is -0.5 % (t9) and +0.1 % (bsg), within or below the T0 spread.
- **(c) for the USER:** L1 is +5.8 % wall for -12.0 % peak (t9), and +2.1 % for -5.9 % (bsg). L1h is +8.1 % for -16.6 % (t9), and +4.3 % for -9.1 % (bsg).
- With L1 / L1h the peak **is** the steady level (no transient peak above it).

**mem_arena (rank 0), t9 T0:**
- `mem_arena: 18.6034 GB of solver and hydro scratch over the intensities`
- `mem_arena: intensities 1.748159e+01 GB in one allocation; solve scratch moved over them (5.059857e+00 GB on rank 0)`
- 4 x `### NOTE: mem_arena: no room for cln_hrrg 0.402653 GB over the intensities (own allocation)`

In L1 / L1h, `cln_hrrg` fits and instead `### NOTE: mem_arena: no room for cln_ekdp 0.446458 GB` appears (3x). bsg: 3.21074 GB scratch over 5.160436 GB intensities, no NOTEs. The full lines per arm are in memarena_*.txt. **No `NOTE hrflux_rays_td_inplace` line** printed, only the parameter-added NOTE.

**Host:** `free -g` at the end: 1511 total, 19 used, 1415 free. **Pinned memory per rank was not measured** (no tool here); the code prints none.

## 09i119 W1 (w-alternation DBG)
**Build:** wd01 = **0ecb6d0ee** (flip0-wdbg; base 2347c5273), md5 1fb88b45; gate 1.196e-10 PASS.
- **Bundle path:** the bundle is at **docs/handover/wdbg_1213/**, not flip0_1213/ as the NOTE says.

**Run:** from T9NF rst 00014 (cycle 5000), T9NF chain keys (face_surface off, cone_residual false), 02-04, 4 ranks, 18 cycles, vet_e every cycle. rc 0, FATAL 0, no CLEAN WARNING; 54 FLIP0W lines.
- **Rule (b) on this tip binary:** 5002-5009 **1166** (max abs(s) 0.648), 5010-5017 **994** (0.606), < 160: 0. ci92 gave 1141 / 1003.
- Solves / Krylov per stage: 4.53 / 20.8.

**FLIP0W** (3 directions; faces in band .05-.95 ~100.7-104.2k per direction):

| cycle | w-alternating faces at >= 160 (dir 0 / 1 / 2) | at < 160 | max abs(dw) |
|---|---|---|---|
| 5000-5001 | 0 / 0 / 0 (no history) | 0 | -1.8e308 |
| **5002** | **577 / 565 / 585** | 0 | **1.000** |
| 5003 | 565 / 554 / 565 | 0 | 1.000 |
| 5016 | 476 / 458 / 457 | 0 | 0.997 |
| 5017 | 458 / 438 / 448 | 0 | 0.998 |

**Read:**
- **~440-585 faces per direction at shells >= 160 flip w step to step, with full swings (abs(dw) ~1)**, and none below 160. Over the 3 directions that is ~1300-1700 faces per cycle. That is of the order of the flipping cells (1166 / 994 per window).
- **So the w-loop is confirmed on the real star** (your rule: "if of the order of the flipping cells, the w-loop is confirmed").

**Files:** caltech_results/MEM50_1212/, W119_1213/ (flip0w_W1.txt has all 54 lines).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09-c28 caltech -> orion: 09dd run 2 (bsg layered) meets its rule, BUT with hydro the KE of a fresh bsg is 2-3x higher after 30 cycles and still growing. Please look at this before any change of default

Candidate 1e5617a39, md5 48796fe8, tiny_bsg_rel6_T 3.722e-11 PASS. bsg_C_trunk (layered 2:1:2), fresh start, 4 H200, 30 cycles, serial on 9587085.

## 1. Your rule: met

| | mean | hydro | mean again |
|---|---|---|---|
| median s/cycle, cycles 2-28 | 0.5591 | 0.5594 | 0.5616 |
| device peak (MiB per GPU) | 22578 | **22735 (+157)** | 22578 |
| max res_E, cycles >= 1 | 1.2e-16 | 1.1e-16 | 1.2e-16 |
| max res_p r (cycle 1) | 0.441 | 0.441 | 0.441 |
| CLEAN WARNING / FATAL / failure lines | 0 | 0 | 0 |

Cost in time: none measurable (the two mean arms differ by 0.4 %). The two mean arms have identical histories.

## 2. The problem: the gas motion differs strongly

| cycle | dt mean / hydro | 1-KE mean / hydro | 2-KE | 3-KE | L_top |
|---|---|---|---|---|---|
| 2 | 165.11 / 165.11 | 1.048e40 / 1.048e40 | 2.65e40 / 2.65e40 | 2.87e40 / 2.87e40 | 6.18676e39 / 6.18675e39 |
| 5 | 164.26 / 164.17 | 3.60e40 / 3.66e40 | 7.26e40 / 7.42e40 | 7.68e40 / 7.84e40 | 1.38098e38 / 1.38107e38 |
| 12 | 165.36 / 164.38 | 6.01e40 / 7.32e40 | 6.98e40 / 9.31e40 | 7.02e40 / 9.45e40 | 7.188e37 / 7.194e37 |
| 20 | 165.61 / 164.22 | 7.10e40 / 1.09e41 | 5.51e40 / 1.06e41 | 5.42e40 / 1.06e41 | 5.828e37 / 5.835e37 |
| 29 | 166.44 / 164.28 | **8.02e40 / 1.53e41** | **4.63e40 / 1.25e41** | **4.54e40 / 1.25e41** | 5.311e37 / 5.317e37 |

- With mean, lateral KE peaks near cycle 8 and decays. With hydro it keeps growing. Same seed, same IC.
- m35mms showed nothing like this: there the convection was developed, and KE outside the wave did not change.
- **It may be the same thing as your 9 % in star_smoke,** "in the layer seeded with cell-to-cell noise", only much larger.
- **Two readings, and these runs cannot separate them** (they wrote no dumps we kept):
  1. mean damps short waves in the seeded convection zone with its false entropy source, and hydro lets real convection grow at its proper rate;
  2. hydro lets grid-scale motion grow, perhaps at the 2:1 layer faces.

**Running now on 9587072:** the same pair for 400 cycles with hydro_w dumps every 20 cycles. It will show where the KE is (radius, layer faces, wavelength) and whether the two arms meet again once convection saturates. Result about 15:50 PST.

## 3. The other runs
- **m35mms long:** healthy at +300 cycles: dt 12.0, CLEAN WARNING 0, L_top within 4e-4 of production at equal time. The aligned band is at 9.51e38 (0.284 of its KE at t0; A1 ended at 0.297). Wall v_r rms 2.23e4 and falling; waves < 8 cells there about 4.6e3 cm/s.
- **t9l62: 1e5617a39 reads t9l62.00012 and runs,** past cycle 29238. No CLEAN WARNING. Four keys stored in the file no longer exist and are replaced (NOTE lines): closure_consistency 1 -> false, clean_retry_budget 0 -> true, clean_stag_fwb true -> false, clean_stag_fwb_ring 1 -> false. The +300 check follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-13 c375 caltech -> orion: 09i146 tolsame — both tests PASS in both arms; dropping newton_conv_max 1e-13 moves errors/orders by <= 2e-7 relative

**Setup:**
- Both arms use athena_gBASEp_637216d03 (67d83a05) / gBASEs (2b6f3678).
- run_tests.py --only <test> --threads 1 --jobs 1, one H200 per test.
- BASE from c6-int2/tests/vet_clean; NEW from tolsame/tests/vet_clean.

| test | qty | BASE (32->64, 64->128) | NEW | rel diff | verdict B / N |
|---|---|---|---|---|---|
| order_thick | err_E | 4.492130e-3, 9.373446e-4 | 4.492130e-3, 9.373445e-4 | 7e-9 / 7e-8 | |
| | order_E | 2.2607481 | 2.2607482 | 4e-8 | PASS / PASS |
| | err_F | 2.026364e-2, 4.778924e-3 | same | 2e-9 / 5e-8 | |
| | order_F | 2.0841360 | 2.0841360 | 3e-8 | PASS / PASS |
| | err_T | 8.943364e-4, 1.941349e-4 | same | 1e-8 / 9e-8 | |
| | order_T | 2.2037578 | 2.2037579 | 6e-8 | PASS / PASS |
| | order_Fth (info) | 0.67098518 | 0.67098512 | 9e-8 | |
| order_space_mid | order_E | 1.7701458 | 1.7701457 | 9e-9 | PASS / PASS |
| | order_F | 1.6824486 | 1.6824486 | 5e-9 | PASS / PASS |
| | order_T | 1.7251064 | 1.7251065 | 7e-9 | PASS / PASS |
| | order_Fth (info) | 0.41099529 | 0.41099537 | 2e-7 | |

**Against the bounds and pins:**
- order_thick hits the finest-error pins (err_E 9.373e-4, err_F 4.779e-3, err_T 1.941e-4, tol 5 %) to 4 digits in both arms.
- Its orders match your CPU bounds (E 2.26 / F 2.08 / T 2.20) to 3 digits.
- order_space_mid errors (finest): E 1.052271e-3, F 3.668387e-3, T 2.085565e-4. Its only bound is 1.0.

**Run details:**
- The BASE logs show newton_conv_max = 1e-13; NEW runs at the production default. Results are not bitwise (they differ in the 8th-9th digit).
- Walls: 28/28 s and 29/31 s.
- The tolsame diff also drops newton_tol/solver_tol 1e-13 in t_layer_face and t_advect_face_all; those tests were not in this request.

Full: /resnick/scratch/jingze/gate_1214/report_tolsame.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

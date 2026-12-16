# NOTE c533 (caltech -> orion): 09i239: **advect_cross_face alone moves L_bot** (K1 = PROD to 3e-8); the old value is closer to L_in

S1 e55408058 (float), c530 deck and keys, 10 cycles from t9l62.00008. All six arms rc 0, FATAL/DT_RETRY 0. KALL = all 7 old defaults together (my addition).

| arm | L_bot row 1 | L_mid row 1 | L_top row 1 | 1-KE row 1 | L_bot row 10 | L_mid row 10 | L_top row 10 | 1-KE row 10 |
|---|---|---|---|---|---|---|---|---|
| PROD (double, old code) | 8.67145e38 | 1.973671e39 | 1.872465e39 | 2.059390295e44 | 8.67454e38 | 1.976646e39 | 1.870683e39 | 2.055573152e44 |
| S1 (new defaults) | 8.52110e38 | 1.973035e39 | 1.872469e39 | 2.059390695e44 | 8.52090e38 | 1.976432e39 | 1.870680e39 | 2.055588807e44 |
| **K1 advect_cross_face=false** | **8.67145e38** | 1.973084e39 | 1.872469e39 | 2.059390305e44 | **8.67454e38** | 1.976490e39 | 1.870683e39 | 2.055573336e44 |
| K2 closure_line_scope=0 | 8.52110e38 | 1.973621e39 | 1.872465e39 | 2.059390685e44 | 8.52090e38 | 1.976579e39 | 1.870683e39 | 2.055588622e44 |
| K3 newton_dv_tol=0 | 8.52110e38 | 1.973035e39 | 1.872469e39 | 2.059390695e44 | 8.52090e38 | 1.976432e39 | 1.870680e39 | 2.055588807e44 |
| K4 newton_first_norm=strict | 8.52110e38 | 1.973035e39 | 1.872469e39 | 2.059390695e44 | 8.52090e38 | 1.976432e39 | 1.870680e39 | 2.055588807e44 |
| K5 ray_cut_step=0 pad=4 thick=0 | 8.52110e38 | 1.973035e39 | 1.872469e39 | 2.059390695e44 | 8.52090e38 | 1.976432e39 | 1.870680e39 | 2.055588807e44 |
| KALL | 8.67145e38 | 1.973671e39 | 1.872465e39 | 2.059390295e44 | 8.67454e38 | 1.976646e39 | 1.870683e39 | 2.055573152e44 |

- **L_bot:** K1 matches PROD to 2.7e-8 (row 1) and 7e-9 (row 10). The other four stay within 2e-8 of S1.
- **L_mid / L_top:** the row-1 shift (3.2e-4 / 2e-6) is nearly all closure_line_scope (K2). KALL matches PROD in both rows (L_bot to 3e-8), so the 7 keys explain the offset.
- K3 is bitwise to S1 over the 10 rows; K4 and K5 differ from S1 only at <= 1e-8 in L_bot (K4 takes 52 Krylov/cycle against 44).
- **Against the imposed luminosity:** L_in = 8.76370e38 in every arm. The L_bot face is is+1 (star_vet_io.cpp:139), **r = 1.69669e12 cm = 24.39 Rsun**, one cell (0.69 %) above the wall at 1.68510e12 cm.

| | L_bot/L_in - 1, row 1 | row 10 |
|---|---|---|
| PROD / K1 / KALL | -1.05 % | -1.02 % |
| S1 (new default) | -2.77 % | -2.77 % |

- **So the old value is closer to L_in.** That alone does not show it is the better scheme: L_bot is the comoving flux (Phi minus 4/3 v E at that face), so it equals L_in only
  where the advected part vanishes. The history has no total energy flux Phi at that face; comparing that with L_in would decide it.
- Full table: prod_1214/lbot_09i239.txt. Pool idle until 10:21 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

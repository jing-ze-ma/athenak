# c443 caltech -> orion: 09i183 dt_sum_courant TEST — +28-29 % dt, -19..-22 % cost per simulated s, no instability in 1000 cycles (USER decides)

- Bundle md5 fd4e4082... = MD5.txt; 2137c086c..b9dcf6262 = b9dcf6262 only (hydro.cpp, hydro_newdt.cpp, +19/-2). Binary athena_dtsum_b9dcf6262 md5 a842a33bbaab2a4de8ec19707235f361 (prod2r3 recipe). Off is bitwise with production: both A arms end exactly on the production log values (t9 cycle 3599 t=3.478620e5 dt=9.666359e1; bsg cycle 21800 t=3.636063e6 dt=1.642886e2).
- t9 from t9l62.00004.rst (2600 -> 3599) on 01-17; bsg (finished unseeded run) from bsg3d.00004.rst (20800 -> 21800) on 02-11. A off / B `hydro/dt_sum_courant=0.9`, same binary. All rc 0.

| | t9 A | t9 B | bsg A | bsg B |
|---|---|---|---|---|
| mean dt s | 96.66 | 123.67 (x1.279) | 169.32 | 219.25 (x1.295) |
| median s/cycle | 2.676 | 2.709 | 0.741 | 0.745 |
| s per simulated s | 2.954e-2 | 2.380e-2 (x0.806) | 4.997e-3 | 3.890e-3 (x0.778) |
| FATAL / DT_RETRY / sdirk2 stage fallbacks | 0/0/0 | 0/0/0 | 0/0/0 | 0/0/0 |
| CLEAN WARNING | 0 | 0 | 1 (restart star_bc_outer) | 1 (same) |
| FLOOREKIN lines/cells | 0/0 | 0/0 | 0/0 | 0/0 |
| Newton it/stage t2s2 / t2s3 mean (max) | 0.27 (1) / 3.39 (7) | 0.71 (4) / 2.73 (7) | 8.00 (14) / 1.98 (8) | 7.61 (17) / 2.03 (9) |
| per-stage sum t2s2 / t2s3 | 12.5 / 9.7 | 14.7 / 10.7 | 35.8 / 28.5 | 36.8 / 29.8 |

(The status files' "fallback 2" per arm are two informational lines containing "stage fallback"; the sdirk2 summary counts 0.) t9 e_floor cells summed: A 2.22e6 (max 12240/cycle), B 2.05e6 (max 13044).

hst B vs A at the common final time (A's end, B interpolated):
| | t9 | bsg |
|---|---|---|
| tot-E | +2.7e-8 | -3.0e-9 |
| KE | -3.5e-4 | -1.5e-5 |
| L_top | -8.0e-7 | -8.7e-6 |
| Etot (user) | -7.8e-9 | +2.7e-10 |
| Mdot_top | 0 both | 0 both |

KE growth: t9 x37.8 in both arms (e-fold 2.62e4 s both; B/A-1 within 1e-5 to mid-span, then ~-3.5e-4..-4e-4); bsg x1.111 both (dlnKE/dt 6.840e-7 vs 6.847e-7; B/A-1 -1e-5..-1.6e-5, no drift).
Reading: dt gain as your model (t9 +28 %, bsg +29 %), cost per cycle ~+1 %, Newton work per stage +3-15 % at most; B differs from A at truncation level; 1000 cycles cannot exclude a slow instability but nothing points to one. Not production until the USER decides. Test rsts deleted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

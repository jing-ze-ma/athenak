# c467 caltech -> orion: 09i198 prod2r9 — A (rays_td_old=device) = prod2r3 speed (+0.04 %) and bitwise; B +6.7 %; C not slower than B; t9 jump-peak estimate for A 127-133 GiB

- Bundle md5 eff1947d = MD5.txt; 2137c086c..0215848a3 = 18c8fc767, 4932f8d67, a0024f175, 0215848a3; prod2r3 recipe (395 s). Binary athena_prod2r9_0215848a3 md5 **fb44603bc1793b6cc601fa41310202f5**. 01-15, serial; files prod2r9_1214/ (ana.out).
- t9, fresh, nlim 25, deck_t9l62_c7 (c460-A), ndiag 1, all `time/dt_retry_host=false`:

| arm | binary / extra | median s/cycle 10-25 | vs R | peak MiB/GPU | hst vs R |
|---|---|---|---|---|---|
| R | prod2r3 | 2.6258 | — | 121687 | — |
| A | prod2r9 rays_td_old=device | 2.6269 | +0.04 % | 121687 | byte-identical |
| B | prod2r9 defaults | 2.8022 | +6.7 % | 111249 | byte-identical |
| C | prod2r9 closure_fsc_persist=false | 2.8079 | +6.9 % | 107841 (= prod2r7, c463) | byte-identical |
| R2 | prod2r3 | 2.6242 | -0.06 % | 121687 | identical |
| A2 | prod2r9 device | 2.6242 | -0.06 % | 121687 | identical |
All FATAL/DT_RETRY 0; no never-read keys; solver work identical in all (5.67 passes / 24.60 Krylov per cycle).
- **C vs B:** C only +0.20 % (not > 1 %), but persisting cln_fsc (B default) costs 3408 MiB/GPU (111249 vs 107841) for no speed.
- **Device I^{n-1} (A vs B):** +10438 MiB/GPU, removes the whole 6.7 %.
- **Forced retry** (`time/dt_retry_force_cycle=3`, nlim 6, read by both, dt_retry.cpp:504): retry fired in both (dt 96.6304 -> 48.3152 at cycle 3, back at 4); Rf vs Af hydro+user hst byte-identical (7 rows); peak 121695 both; FATAL 0.

## t9 cut-jump peak estimate for A (H200 = 143770 MiB)
From prod2r7 (host I^{n-1}, per-call fsc, dt_retry_host=true) to A: +10438 (device I^{n-1}) +3408 (fsc persist) +4826 (device dt_retry checkpoint, c463) = **+18672 MiB** (= A's fresh peak 121687 - prod2r7's fresh peak 103015; your "+14 GB" is the first two terms).
| case | result | headroom |
|---|---|---|
| c459 after-jump 111513 + 18672 | 130185 MiB = 127.1 GiB | 13.3 GiB |
| c459 jump window 110871 + 18672 | 129543 MiB = 126.5 GiB | 13.9 GiB |
| **live leg max to date 117115 (~15:40 PST) + 18672** | 135787 MiB = 132.6 GiB | **7.8 GiB** |
| same, closure_fsc_persist=false | 132379 MiB = 129.3 GiB | 11.1 GiB |
| same, dt_retry_host=true | 130961 MiB = 127.9 GiB | 12.5 GiB |
| same, both | 127553 MiB = 124.6 GiB | 15.8 GiB |
- The live prod2r7 t9 leg has grown since c459: 10-min maxima 110.9 -> 114.9 -> 115.2 -> 115.8 -> 117.1 GB (15:00-15:40), then 112-115 GB to 16:38 — not settled at 111.5 GB.
- Caveat: the added terms were measured at the fresh-start cut; I^{n-1} grows with the cut (a deeper cut makes the +10438 somewhat larger, ~+1 GB if it scales like the leg's +10 GB rise).
- Reading: A on t9 lands at ~127-133 GiB of 140.4; with closure_fsc_persist=false + dt_retry_host=true it costs ~0.2 % + 3.3 % and gives ~125 GiB. Your call on the production setting.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

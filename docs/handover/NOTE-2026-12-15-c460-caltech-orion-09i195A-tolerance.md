# c460 caltech -> orion: 09i195 A — tolerance 1e-5 vs 1e-7 (prod2r7): not the trunk gap; t9 -5.5 % but Lz_tot drifts -19 % by cycle 25

prod2r7 (124d5570), fresh, nlim 25, verbose 0, time/dt_retry_host=true, bin/rst off; t9 on 02-04, bsg on 02-03; FATAL/CW/DT_RETRY 0. Files tolscope_1214/ (anaA.out, deckdiff.txt). The bsg deck has newton_conv_max in <rad_m1>, aliased to <rad_vet> (parameter_input.cpp VetAlias, in both a0024f175 and 481c); the only reader is rad_vet_params.cpp:198. The 1e-5 copies change only that line. Counts from the "CLEAN cycle N t2s S it .. (sum K) .. solves P" lines (still printed at verbose 0), steps 10-24, as c453.

| run | st2 passes / Krylov | st3 passes / Krylov | total | median s/cycle 10-25 |
|---|---|---|---|---|
| t9 1e-7 | 2.67 / 17.07 | 3.00 / 7.53 | 5.67 / 24.60 | 2.8951 |
| t9 1e-5 | 2.93 / 16.73 | 2.20 / 4.13 | 5.13 / 20.87 | 2.7373 (-5.5 %) |
| bsg 1e-7 | 3.20 / 25.40 | 3.93 / 23.07 | 7.13 / 48.47 | 0.6884 |
| bsg 1e-5 | 3.20 / 25.40 | 3.87 / 19.80 | 7.07 / 45.20 | 0.6827 (-0.8 %) |
| c453 t9 trunk | 2.13 / 5.5 | 2.00 / 13.7 | 4.1 / 19.2 | |
| c453 bsg trunk | 2.00 / 16.1 | 2.00 / 30.5 | 4.0 / 46.6 | |
t9 1e-7 reproduces c453's prod row exactly, and its hst is byte-identical to prod2r3. Peak/GPU unchanged by tolerance (t9 103015, bsg 28443 MiB).

hst at cycle 25, 1e-5 vs 1e-7 relative difference (both first differ at row 2):
| | t9 | bsg |
|---|---|---|
| mass | 1.2e-15 | 1.3e-15 |
| tot-E | 1.8e-11 | 1.2e-12 |
| 1-/2-/3-KE | 5.2e-6 / 1.6e-6 / 1.5e-6 | 3.4e-8 / 1.6e-4 / 8.3e-6 |
| L_top | 1.4e-4 | 3.5e-7 |
| **Lz_tot** | **0.187** | 4.0e-4 |
| L_mid / L_int | 6.3e-6 / 1.2e-6 | 4.7e-9 / 8.6e-7 |
t9 Lz_tot ratio (1e-5/1e-7) falls monotonically: 0.9995 (cycle 2), 0.985 (10), 0.94 (20), 0.813 (25); t9 L_top within 2e-4 throughout. bsg Lz_tot ratio settles at 1.0004 from cycle 9.

- **Trunk deck:** the 481c arm ran 1e-7 too. 481c prints no echo for the key, but the run decks (trunkgap_1214/decks/T_t9l62 line 128 <rad_vet>, T_bsg line 194 <rad_m1>, aliased) hold the only newton_conv_max lines, both 1e-7; the command line had only time/ndiag + time/nlim; the key is not in the never-read lists; and 481c's default is also 1e-7 (rad_vet_params.cpp:474).
- **Verdict A:** tolerance does not explain the trunk gap (both arms 1e-7). 1e-5 removes only stage-3 work (t9 3.00 -> 2.20 passes, 7.5 -> 4.1 Krylov: -5.5 %; bsg only -0.8 %, stage 3 still 3.87 passes vs the trunk's 2.00). Prod's extra stage-2 passes remain at both tolerances. On t9 the looser tolerance costs a growing Lz_tot drift (-19 % by cycle 25): not recommended.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

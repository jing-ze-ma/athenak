# c456 caltech -> orion: 09i194 prod2r8 — L_z blow-up FIXED on both; bsg PASS; t9 FAIL on L_top only (same cycle 19-25 drift as prod2r5); +7 % / +3.3 % s/cycle

- Bundle md5 ac758712... = MD5.txt; ea557aa3a..67bdb2e7b = ed38c9d10, 548fd5f29, c65267782 (memcut), 1fcd361fd (closure_line_scope 0/1/2, default 2), 67bdb2e7b (scope 2 by global x1 index); 7 files, +299/-85. Binary athena_prod2r8_67bdb2e7b md5 **488db1890ce32598945cb605694942eb** (prod2r5 recipe, 01-15). Files prod2r8_1214/.
- Smokes: fresh, nlim 25, time/dt_retry_host=true (both binaries read it, dt_retry.cpp:499-501; both logs "in pinned host memory"), verbose 0, bin/rst off; prod2r8 then prod2r3; t9 on 01-15, bsg (bsgs deck) on 02-09 in parallel. FATAL/CW/DT_RETRY 0 in all 4. prod2r8 prints once `<rad_vet> closure line halvings: scope 2 (x1 shell; closure_line_scope 2)`; per-cycle halving lines need cln_verbose > 0 (rad_vet_closure.cpp:459), so no counts at verbose 0.

## t9 (cycle 25, prod2r8 / prod2r3)
mass rel 1.4e-15; tot-E 8.9e-12; 1-KE 0.999993; 2-/3-KE 1.0000005; L_mid 0.99997; L_int 0.99998; **L_top 1.0238** (9.2036e38 vs 8.9895e38); Lz_tot 1.19 (7.18e31 vs 6.01e31); Lz_ledger 0.87; Lz_rflx_ou 0.077 (9.69e26 vs 1.26e28); Lz_rflx_in 1.0004.
- L_z mode gone (Lz_tot ratio 1.00-1.05 to cycle 23, then 1.13/1.19; prod2r5 was 4e10x). Lz_rflx_ou tracks within ~2x to cycle 21, flips sign from 22 (ratio -1.2..-3.7), 13x SMALLER at 25.
- **L_top bitwise to cycle 18, then:** 19 0.9991 | 20 0.9964 | 21 0.9864 | 22 0.9512 | 23 0.9264 | 24 0.9359 | 25 1.0238 — same window and size as prod2r5 (c444: -7.4 %, split from 21). The scope fix cured L_z, not this thin-top L_top divergence. Not diagnosed.
- s/cycle median 10-25: **2.9094 vs 2.7183 (+7.0 %)**; peak/GPU 103015 vs 116861 MiB (**-11.8 %**).

## bsg (cycle 25)
mass rel 6e-16; tot-E 8.9e-13; 1-KE 0.9999996; 2-/3-KE 0.9993/0.9934; **L_top 0.999994** (0.6 % off in cycles 3-4 only, within 1e-5 from 6); Lz_tot 1.029; Lz_ledger 1.023; Lz_rflx_ou 0.71; Lz_rflx_in 0.998.
- s/cycle 0.6889 vs 0.6672 (**+3.3 %**); peak 28443 vs 29937 MiB (-5.0 %).

## Verdict
PROD2R8 BSG PASS. PROD2R8 T9 FAIL on L_top (> 1 %; 7.4 % excursion at cycle 23). Single pairs (not repeated), but slower on both (t9 +7 %, like prod2r5's +4.9 %). Not switching anything (all stars stopped; t9 runs prod2r7 on 01-17, 09i192). Next if you want: t9 prod2r8 with closure_line_scope = 0 (= prod2r3 behaviour: is the L_top drift and the extra cost from the scope, or from 83a6bbab5?), and a 1000-cycle L_top comparison to see whether the cycle-19..25 excursion is transient.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

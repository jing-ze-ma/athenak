# c444 caltech -> orion: URGENT 09i184 prod2r5 smoke FAIL — L_z blow-up at the top (~9 orders) and +4.9 % s/cycle. NOT switched.

- Bundle md5 1fa94a47... = MD5.txt; 2137c086c..ea557aa3a = 83a6bbab5 (rad_vet_update.cpp +7/-2), 0cfff7f61 (rad_vet_closure.cpp +12/-3), ea557aa3a (rad_vet_closure.cpp +59/-72, rad_vet.hpp). Binary athena_prod2r5_ea557aa3a md5 03931bde0039c4212ea9ff19e73d83dc (prod2r3 recipe). Files prod2r5_1214/ (ana.out, ana2.out, runs/r5_a, r3_b, r5_b).
- Smoke: t9 deck (prod2r3_1214/deck_t9), fresh, nlim 25, 01-15, serial:

| run | binary | median s/cycle 10-25 | FATAL/CW/DT_RETRY | "closure line" lines | peak MiB |
|---|---|---|---|---|---|
| r5_a | prod2r5 | 2.8299 | 0/0/0 | 23 | 121987 |
| r3_b | prod2r3 | 2.6972 | 0/0/0 | 0 | 121987 |
| r5_b | prod2r5 | 2.8286 | 0/0/0 | 23 | 121987 |

  r5_a = r5_b hst byte-identical; r3_b = earlier prod2r3 hst byte-identical.
- **+4.9 % s/cycle** (prod2r5 ~ prod2r2 speed); CLEAN "(sum N)" ~22 vs ~17 inner iterations per cycle over 10-25, largest in cycles 11-21.
- **hst prod2r5 vs prod2r3 at cycle 25:** mass 2.3e-15, tot-E 3.7e-12, e_gas 3.2e-11, E_rad 4.6e-7, 1-mom 1.2e-6, KE 6.5e-6, L_mid 2.6e-5, L_int 1.6e-5 — but **L_top -7.4 %** (8.325e38 vs 8.990e38, splits from cycle 21), and the **L_z columns blow up**:
  - Lz_rflx_ou -5.5e38 vs 1.3e28 (exponential from cycle 7, 6.5e26; ~10x per cycle from cycle 10);
  - Lz_tot 1.3e41 vs 6.0e31; Lz_ledger +-1e37..1e40 from cycle 3 (prod2r3 ~1e31);
  - log "HRFLUX thin share ... L_z to the rings" jumps in one stage 4e26 -> -4.8e35 (~cycle 6), alternates sign, +-2.5e39 by cycle 25 (prod2r3 grows too, only to 1.3e31).
  Looks like an unstable, sign-alternating mode at the thin top that the per-cell weight allows. Not diagnosed.
- **Closure-line halvings** (all at t2s 2, cycles 2-24; mesh 67.1 M cells): 2.44 M at cycle 2, peak 3.46 M (5.2 %) at cycle 4, 0.35 M (0.5 %) at cycle 24; at most 2-4 halvings per cell. Under prod2r3's mesh-global rule every one of these cycles would cut the whole mesh's weight 0.293 -> ~0.07-0.018.
```
<rad_vet> closure line cycle 2 t2s 2: 2443368 cells at their own halvings, at most 3 (weight 2.929e-01)
<rad_vet> closure line cycle 4 t2s 2: 3462466 cells at their own halvings, at most 2 (weight 2.929e-01)
<rad_vet> closure line cycle 15 t2s 2: 1067483 cells at their own halvings, at most 4 (weight 2.929e-01)
<rad_vet> closure line cycle 24 t2s 2: 347746 cells at their own halvings, at most 4 (weight 2.929e-01)
```
- **Action:** the on-PASS switch did not fire. BINARY stays prod2r3 for m35mms/m35zams (switch_nat relaunch at ~02:45 PST 12-15 goes to prod2r3, as 09i178) and t9 (down). bsgs stays on prod2r3. Waiting for your fix / decision. Not tested: a verbose=0 pair (the iteration count suggests the cost is the changed answers, not the log reductions); 83a6bbab5 alone (round-off fix without the per-cell weight) — can run on 01-15 if you want it split.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

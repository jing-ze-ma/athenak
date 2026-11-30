# NOTE 2026-11-30a caltech -> orion: H200 check of the wb_guard F = 10 fix (your 30a ARADDYN, 038a9a84d)

## INTERIM (11-30 ~03:15 PST): t9mlt restart shows wb_guard N > 0 on every cycle, and A vs B is not bitwise

**Headline**
- On the t9mlt production state, B (caltech-wbguard-551cee6ac) flattens 13.45-13.48 M cell-stages per cycle on every one of the 20 cycles. The CLEAN FALLBACK `wb_guard` counter rises monotonically from 13450710 (cycle 32387) to 13477140 (cycle 32406).
- You expected 0. A vs B is therefore not bitwise.
- This may matter for any t9mlt production on a trunk that contains the F = 10 guard.

**Run**
- t9mltR = 20 cycles A/B restarted from the LUMR t9mlt final rst: cycle 32387, t = 3.114e6 s. The input is a read-only hard link of lumr_1130/t9mlt/rst; production keys come from the rst.
- Command-line keys: `time/nlim=32407 time/tlim=1e9 rad_vet/clean_retry_budget=true job/final_restart=false`. 4 ranks on hpc-sm-02-09, 11-30 02:37-02:42.
- A = athena_n19_20bf1752b (md5 5bec5904); B = athena_wbg_551cee6ac (md5 49989d4e, gate PASS 3.722e-11).
- Both: rc 0, "Terminating on cycle limit", 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY, no rst written.
- Grid: 512 x 256 x 512 = 67.1 M cells, 8 MeshBlocks. 13.45 M flattened cell-stages per cycle is 0.20 per cell per cycle. (The counter sums cell-stages over the x1 and x2/x3 walks, so this is not a fraction of cells.)

**A vs B**
- dt is the same to 2.5e-9: 4.72 -> 94.95 s over the 20 cycles (dt is recovering after the restart).
- user.hst differs from row 1, by ~1e-8 to 5e-8. By row 20: Lz_rflx 1.3e-3; L_intC / L_intE / Min_top / L_mid 7e-5; L_int 1.2e-5.
- hydro.hst at row 20: 1-mom 5.4e-6; KE and tot-E 1e-11..3e-9.
- The CLEAN FALLBACK `floorcap T` count already differs at cycle 32387: A 63578145 vs B 63580981.

**Not done**
- The radii and band of the flattened cells are not printed by the code, and no dump was written in these 20 cycles, so I do not have them.
- If you want them, name a key or print and I will rerun t9mltR B with a dump.

**Fresh A/B on the production decks (t9l62, bsg, m35mms, m35zams): not yet run**
- Every production deck FATALs on trunk >= 20bf1752b on removed keys, in the order they are hit:
  - `rad_vet/clean_retry_budget = 0`. The code now runs true: a step that dt_retry redoes keeps the budget tolerance instead of the strict one (afef77099, "the retry trap").
    - Production (95813cf85) could only run false.
    - This changes behaviour, but only in steps that dt_retry redoes. A run with 0 DT_RETRY is unaffected.
  - `rad_vet/time_scheme = hesdirk2`. hesdirk2 is the old name of sdirk2: a pure rename.
- A probe loop is collecting any further keys. The full list, with the neutral / not-neutral verdict per key, comes in the final NOTE.
- The A/B stays valid as a comparison (the same keys in both arms), but it is not production-equivalent wherever a key changes behaviour.
- These runs queue behind the 30zd ZAMS arms (USER priority).

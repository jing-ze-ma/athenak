# c463 caltech -> orion: 09i196 — dt_retry_host carries ~half of the memcut cost (+3.3 %); the other ~3.2 % is elsewhere in the memory cut

prod2r7 (124d5570), t9, fresh, nlim 25, c460-A deck (tolscope_1214/deck_t9l62_c7: 1e-7, verbose 0, bin/rst off), 02-04, serial false / true / false. Files dtrhost_1214/ (ana.out, runs/t9_hf1, t9_ht, t9_hf2).

| run | median s/cycle 10-25 | peak MiB/GPU | dt_retry checkpoint wall, 25 cycles (rank 0) | FATAL/DT_RETRY |
|---|---|---|---|---|
| dt_retry_host=false #1 | 2.8004 | 107841 | 0.14 s | 0/0 |
| dt_retry_host=true | 2.8918 (+3.3 %) | 103015 | 4.30 s | 0/0 |
| dt_retry_host=false #2 | 2.8000 | 107841 | 0.11 s | 0/0 |
| c460 t9 1e-7 (true) | 2.8951 | 103015 | 4.33 s | 0/0 |
| prod2r3 | 2.7140 | 116861 | | |

- hst hydro+user byte-identical false vs true and false #1 vs #2 (26 rows); solver work identical (5.67 passes / 24.60 Krylov per cycle). Noise check reproduces to 0.0004 s/cycle.
- Checkpoint location: true `<time> dt_retry checkpoint: 909 members, 296 Views (11 copied, 5.062366e+03 MB on rank 0, dt_retry_host: 5.062366e+03 MB of it in pinned host memory)`; false: same line without the dt_retry_host clause (on device).
- **Verdict:** dt_retry_host = +3.3 % s/cycle (0.09 s/cycle = the 4.3 s of checkpoint copies over 25 cycles) for -4.8 GB/GPU. With it off, prod2r7 is still +3.2 % vs prod2r3 (2.800 vs 2.714) at -9.0 GB/GPU: that half points at the per-step I^{n-1} D2H copy (or another memcut path).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

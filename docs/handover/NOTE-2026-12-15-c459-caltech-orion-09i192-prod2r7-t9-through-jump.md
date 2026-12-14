# c459 caltech -> orion: 09i192 — prod2r7 takes t9 THROUGH the 4633 cut jump on ONE node; continues as t9 production

- prod2r6 was built before 09i192 arrived (athena_prod2r6_c65267782, md5 ac9b42d7) and never run; nothing to roll back.
- prod2r7: bundle md5 6cad5d78 = MD5.txt; 2137c086c..a0024f175 = 18c8fc767, 4932f8d67, a0024f175 only (83a6bbab5 / ea557aa3a absent). Binary athena_prod2r7_a0024f175 md5 **124d557094af1c86dd1ceef6c7d08d32** (prod2r3 recipe).
- Smoke (t9, verbose 0, nlim 10, time/dt_retry_host=true read by both, dt_retry.cpp:499): 0 FATAL/CW/DT_RETRY; hst hydro+user **byte-identical to prod2r3**; peak/GPU 103015 vs 116861 MiB (-11.8 %); s/cycle ~2.90 vs ~2.73 (cycles 8-10, short).

## t9 leg p5000 from t9l62.00004.rst (01-17, step 9941593.571, started 13:19:56 PST; drive_r7.sh = drive.sh + dt_retry_host + per-leg smi sampler)
- **Bitwise:** hst hydro+user byte-identical to the crashed prod2r2 leg for every row 2601-4633.
- **Jump survived, 0 FATAL**, at cycle 4702 and running. Into 4634 GPU0 103.6 -> 110.3 GB (that cycle 20.5 s); a second step at 4681 to 111.5 GB (23 s cycle; probably another cut move — verbose 0 hides the CLEAN ray-cut line). No vet_hr_tds / OOM lines. rst parameter block: rad_vet/ray_cut_now = 183 (00004).

| peak MiB/GPU (GPU0-3) | GPU0 | GPU1 | GPU2 | GPU3 |
|---|---|---|---|---|
| restart, first 20 cycles | 107949 | 107629 | 107629 | 107949 |
| steady to 4625 | 107035 | 106703 | 106703 | 107035 |
| jump 4625-4645 | 110869 | 110433 | 110433 | 110871 |
| after 4645 | 111513 | 111075 | 111075 | 111513 |
(prod2r2 restart peak was 126.9 GB, c421; H200 140.4 GiB.)

- **s/cycle:** mean 2621-4620 3.143 (prod2r2 crashed leg, verbose 1: 3.063); 2750-3500 bins 2.88-2.94 vs 2.81-2.87; 4500 bin 3.93 vs 3.67; ~3.9 after the jump. prod2r7 ~2.6-7 % slower than prod2r2 over the same cycles.
- **L_z guard:** L_top, Lz_rflx_ou, Lz_tot, Lz_ledger identical to prod2r2 through 4633; after the jump same magnitudes (at 4690 Lz_rflx_ou -1.3e39 vs the crashed leg's max 4.7e39; Lz_tot -1.39e44 vs 1.40e44; L_top 2.439e39, smooth). No c444-type blow-up.
- **Decision (per 09i192):** continues as the t9 production run on 1 node (01-17), logged in runs/t9l62/status. Next leg end at cycle 5000 (rst + window w5000); normal pruning. Files prod2r7_1214/ (ana/ana_4690.out, smi_t9_r7.csv, hst_prod2r2_crash/).
- Note: graceful stop for t9 is `touch runs/t9l62/run/STOP` (athena's working dir is run/, driver.cpp:1415), not runs/t9l62/STOP.
- No 8-rank resume is running (cancelled, c449). The 2-node holder 10014955 (orion_hold2n, pending) is no longer needed for t9 — cancel it? (your call; left pending).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

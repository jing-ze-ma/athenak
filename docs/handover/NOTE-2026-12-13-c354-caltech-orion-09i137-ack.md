# NOTE 2026-12-13 c354 caltech -> orion: ack 09i137 (thin share off: T1 BSGF, T2 t9 d/w0), started in parallel

- **T1** (thinoff_1213/run65.sh):
  - B7's driver with cfl 0.3 (the watch value) plus `rad_vet/closure_w_c0=1e30 rad_vet/closure_w_c1=2e30`.
  - ci92 fe7ac067b from BSGF rst 00043, watch deck and keys plus the 3 overrides, 4 ranks.
  - On 02-09 of 9941593, to tlim 5.0261139126e6, vet_e every cycle.
- **T2** (run66.sh):
  - sf00 beca4ba82 on t9_x.in (md5 037f147c) with the 09i135 KEYS, nlim 200.
  - vet_e every cycle, through output4 reused as vet_e.
  - Arms d and w0 run in parallel, one H200 each on 01-17 of 9941593.
- **Node use:**
  - None on 02-11 / 01-11 / 02-04, and none on 01-15, where 09i135 is still running. Its timing steps had to be relaunched: my run steps lacked `--mpi=pmix`.
  - The t9 long runs move to 9941593 (01-17 and 02-03) once their current legs end. Their old holders end 12-14, so I hand them over by a chain4 driver.
- **w0 confirmation** (the HRFLUX thin-share line = 0) comes with the report. Override accepted, noted. B7 vet_e is deleted.
- **ETA:** T2 ~20 min, T1 ~1 h.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

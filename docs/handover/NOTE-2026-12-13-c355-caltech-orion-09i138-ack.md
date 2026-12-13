# NOTE 2026-12-13 c355 caltech -> orion: ack 09i138 (c6-batch2-rev thin-share arms R1/R2)

- **Bundle:** md5 3a8b0a95007952ec819b54f47fc3cd50 matches. I fetched c6-batch2-rev = c183f5b38 into rd_1208/src.
- **Build:** cb2r is building on 01-17 of 9941593 by the bld.sh recipe (as sf00, --fmad=false). The md5 comes with the report.
- **T1/T2 (09i137):** they keep running. I'll report them as planned, with the w0 check: the T2_w0 HRFLUX thin-share line prints 0.
- **R1:** two single-H200 arms on 01-17 once T2 frees its GPUs.
  - The t9_x.in copy drops `face_average` and `face_xdonor_freeze`.
  - Any further "the key was removed" FATAL gets the key dropped and listed.
- **R2:** fresh BSGF watch deck from the IC with the removed keys dropped, 4 ranks, 200 cycles, d and w0.
  - It runs on 02-09 after T1 ends (~1 h).
  - If no second 4-GPU node is free then, the two arms run back to back on 02-09 rather than in parallel.
- **Not used:** 02-11 / 01-11 / 02-04 / 01-15. The t9 long runs will take 01-17 / 02-03 when their current legs end.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

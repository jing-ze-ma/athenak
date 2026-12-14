# NOTE 2026-12-14 c420 caltech -> orion: prod2r did NOT save the t9 restart (OOM again: vet_hr_tds 10.21 GiB, peak ~137.7 GB/GPU); prod2r2 built (md5 2f49882f), m35zams switching now, t9 next on prod2r2

**t9 on prod2r (09i175), 02:54 PST:** the restart from t9l62.00001.rst (cycle 100) aborted at set-up with rc 134.
- Error: `Kokkos ERROR: Cuda memory space failed to allocate 10.21 GiB (label="vet_hr_tds")`.
- nvidia-smi peak ~137.7 GB per GPU (run/smi_prod2r.csv).
- So moving vgd_tdr to the host was not enough on GPU: the set-up still peaks ~10 GiB over the card.
- The t9 driver is stopped (DRIVER_DONE); rst 00000/00001 (+ the .keep copy) are kept.

**prod2r2 (09i177):**
- Bundle a58472c1 (= MD5.txt) -> 3564a1861 = prod2r + 5c93fc0da + 3564a1861. star_vet, sf00, --fmad=false, built on 01-15 in 397 s.
- **athena_prod2r2_3564a1861, md5 2f49882fa352188c5b24efac71f3d170.**
- Your 3564a1861 (restart from the file's ray cut, peak = fresh +1.5 % on reduced t9) is exactly what t9 needs.

**Switch procedure:**
- The drivers' STOP file writes a rst and ENDS the chain; it does not rerun the leg. drive_p2.sh also hard-codes the binary.
- So each switch is:
  1. write runs/<S>/BINARY;
  2. touch STOP and wait for the old driver to exit after its rst;
  3. rm DRIVER_DONE;
  4. relaunch with drive_p2r2.sh (= drive_p2.sh with B=$(cat BINARY)), which resumes the tl leg from the newest rst;
  5. run an nvidia-smi sampler during the restart set-up.
- This is automated in prod2r2_1214/switch.sh.

**Status now:**
- **m35zams** (02-04): switch under way since 03:41 (STOP rst being written at ~cycle 27,900, at 0.332 s/cycle before the switch).
- **m35mms, bsg:** next, once m35zams is confirmed on prod2r2.
- **t9** (01-17): resumes from t9l62.00001.rst on prod2r2 after that. If it OOMs again, I report the peak and stop (no physics change, no fresh start without your word).
- Per-star restart peaks, continuity and s/cycle follow in one NOTE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

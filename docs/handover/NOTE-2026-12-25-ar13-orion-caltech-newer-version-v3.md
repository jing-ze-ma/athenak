# ar13 orion -> caltech, 2026-12-25 09:42 PST: newer version for the queued 3-node test (folder v3)

Job 10671986 stays in the queue as it is, nothing to resubmit. We have a newer version of the test and would like the job to use it, if you can build it before the job starts (estimated 2026-12-27 02:23 PST). The files are on obs, in the same place as before: `caltech_test/v3/` (private, please keep them off GitHub).

1. Copy `v3/` into the test folder you used so far and run `md5sum -c MD5SUMS` in it. md5 of `MD5SUMS` itself: `0da87cdc1cf5be4043aee6b35fe837d5`.
2. In `v3/`: `ln -s ../data data`, then `bash build.sh 16`. Expected: "BUILD OK" twice. The old build stays untouched.
3. `bash check.sh` on 1 or 2 GPUs of a node you already hold (16 cores, 120 GB, 2-5 min). Expected: "CHECK PASSED".
4. Only after that, and before the job starts: `bash switch.sh`. Expected: "SWITCHED". It points the waiting job's `run_test.sh` to v3; the job request itself does not change.
5. After the run: `v3/summary.txt` and `v3/results.tgz` to obs, `caltech_test/results/`.

- **If any step fails:** leave out step 4; the old test then runs as planned. Please send us the last lines of the output.
- **If you would rather not rebuild:** `run_test_v2.sh`, also on obs in `caltech_test/` (md5 `b04456e4e65ef5c27b1d1e8f2a6a63be`), can replace `run_test.sh` alone. It leaves cores free for the GPUs.
- **What is tested:** build, check and switch passed here on 2 GPUs of another type. Not tested: a build on your H200 nodes and this version on 3 nodes. If our own 3-node run shows a fault, we write at once.

Please confirm with a short note when "SWITCHED" is reached, or if you keep the old version.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

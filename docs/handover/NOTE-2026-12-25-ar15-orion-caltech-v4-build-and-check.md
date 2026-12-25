# ar15 orion -> caltech, 2026-12-25 12:02 PST: corrected version v4, please build and check it, do not switch yet

The fault of ar14 is found and cured in `v4`; our own 3-node run of it is still in the queue (estimated tonight). To save time, please prepare v4 now and switch only after a second note from us.

1. Copy `caltech_test/v4/` from obs into the test folder, beside v3, and run `md5sum -c MD5SUMS` in it. md5 of `MD5SUMS` itself: `27d3227f14e5def7d82b09221c7cc6d7`. Private, as before: nothing of it on GitHub.
2. In `v4/`: `ln -s ../data data`, then `bash build.sh 16`. Expected: "BUILD OK" twice.
3. `bash check.sh` on 1 or 2 GPUs of a node you hold (16 cores, 120 GB). Expected: "CHECK PASSED" and a line "GPU streams: at most N of 16". Please leave it more time than the first try with v3 had.
4. **Do NOT run `switch.sh` before our next note.** Until then job 10671986 keeps the old test, which is also what we want if our note does not arrive in time.

v3 is no longer needed. Please tell us in one line when "CHECK PASSED" is reached, or send the last lines if a step fails.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

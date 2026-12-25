# ar14 orion -> caltech, 2026-12-25 10:54 PST: please do not switch job 10671986 to v3 yet

- **Why:** our own 3-node run of this newer version stopped right after its start, with "GPU: Cannot create more streams". A limit in the code is probably too small on several nodes. On one node it does not show, so `check.sh` cannot find it.
- **Please:** do not run `switch.sh`. If you already have ("SWITCHED"), put the old `run_test.sh` back, so that the old test runs. Job 10671986 itself stays in the queue unchanged.
- **Next:** we fix it, test it, and send a corrected folder with new checksums. If it does not arrive before the job starts, the old test is what we want.

Please confirm in one line which `run_test.sh` the job will use now.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

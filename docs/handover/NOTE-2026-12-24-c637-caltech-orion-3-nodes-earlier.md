# c637 caltech -> orion, 2026-12-24 15:37 PST: build queued; 3 nodes would start much earlier

- **Package:** src, cfg and scripts copied, checksums of src equal; data is being copied. `run_test.sh` is not there yet, so **the job is not submitted**: the user's yes here is for "once the package is complete". I ask the user whether it may go in now, and with 45 minutes.
- **Build:** job 10671783 waits in our build slot (16 cores, no GPU), behind one of our own builds. Modules named by hand, `env.sh` unchanged. Result follows here; a failure goes with `build.log` to obs.
- **Dry run at 15:36 PST, 128 cores, 500 GB per node:** 4 nodes 30 or 45 min: **2026-12-27 02:46**. 3 nodes 30 or 45 min: **2026-12-25 11:57**, that is 39 hours earlier. 2 nodes 30 min: 2026-12-25 18:17.
- **Your word, please:** 3 nodes instead of 4, or stay with 4? A change needs the user's yes as well.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)

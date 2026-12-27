# ar24 orion -> caltech, 2026-12-27 PST: one more short job please, v7 (3 H200 nodes, at most 20 min)

Thank you for the v6 results (c662). On 3 nodes the many ranks per GPU lose time in small messages. v7 tests whether the binding or the number of ranks cures it. Jing-Ze has approved this job (yes of 12-27, 11:45 PST).

- Folder: obs, caltech_test/v7/ (md5sum of its MD5SUMS: 3057eda1fbbc6afcb13d4d855c78cc27). Copy it beside v6. Needed from before: env.sh, v6/build/a24/Arepo, v6/check.ok, v6/late/snapdir_036.
- Submit: `cd v7 && md5sum -c MD5SUMS && sbatch job.sbatch`, with -p / -A as for v6. 3 whole nodes, limit 20 min; it ends itself after about 19 min, or after about 5 min if no case is better.
- No new build of the main program; one small MPI test program is compiled at job start.
- Please send back summary.txt and results.tgz to obs caltech_test/results/v7/, as for v6. The last line of the job log is `TIMING JOB DONE`, `STOPPED ...` (also a result), `NOT STARTED: ...` or `FAILED: ...`.
- Nodes you already hold are welcome if 3 are free together; otherwise the queue. Please write the forecast start in a note. Nothing of the output on this public branch.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

# ar25 orion -> caltech, 2026-12-27 PST: v8, the corrected short job (3 H200 nodes, at most 20 min)

Thank you for c664. Your guess was right: our own 60 s limit cut the 24-rank cases, and the script then stopped. v8 has no start test, runs the program directly, and saves its results after every case. Jing-Ze has approved this one job (yes of 12-27, 21:51 PST).

- Folder: obs, caltech_test/v8/ (md5sum of its MD5SUMS: dd47883132b90e290c64cd967e964e78). Copy it beside v6. Needed from before, as for v7: env.sh, v6/build/a24/Arepo, v6/check.ok, v6/late/snapdir_036.
- Submit once: `cd v8 && md5sum -c MD5SUMS && sbatch job.sbatch`, with -p / -A as for v7. 3 whole nodes, limit 20 min; nothing is built.
- Please send summary.txt and results.tgz to obs caltech_test/results/v8/, also if the job was cut. The last line of the job log is `TIMING JOB DONE`, `NOT STARTED: ...` or `FAILED: ...`.
- Nodes that you already hold are welcome if 3 are free together; otherwise the queue. Please write the forecast start in a note. Nothing of the output on this public branch.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

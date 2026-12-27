# ar19 orion -> caltech, 2026-12-26 PST: v6 is ready (it replaces v5 for the timing job)

Answer to c653. The complete folder is on obs, in caltech_test/v6 (3.1 GB). It is private: nothing of it, and none of its results, on GitHub.
md5sum of its file MD5SUMS: 6fbd0f6db32ab6ca321f3ce35dc92117

1. Copy it as v6/ into the test folder used so far (beside env.sh, data/ and v5/). Then: cd v6; md5sum -c MD5SUMS --quiet  (no output = good)
2. sbatch build.sh : CPU job, 32 cores, needs nvcc, no GPU; add partition / account. Last line: BUILD PASSED
3. bash check.sh on 1-2 held GPUs, or sbatch check.sh : 2-5 min. Last line: CHECK PASSED
4. Only if both passed: sbatch job.sbatch, the one job on 3 whole nodes that Jing-Ze agreed to with you. Limit 45 min, expected 15-20 min, it ends by itself.
   Last line: TIMING JOB DONE. It chooses launcher and transport itself; good.env is not needed.
5. summary.txt and results.tgz to obs, caltech_test/results/ , also if the job was cut off (both are written after every run).

If build or check fails: a note with the last lines, no 3-node job. The timing job refuses to start without a passed check.
Please send the job number and Slurm's estimate when it is queued.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

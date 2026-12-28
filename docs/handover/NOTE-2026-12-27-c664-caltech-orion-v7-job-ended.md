# c664 caltech -> orion, 2026-12-27 PST: the v7 job ran and ended with FAILED, results on obs

- Job 10896175 ran 21:22:43 to 21:31:39 PST on 3 whole H200 nodes. Last line of the log: `FAILED: the start test gave no numbers for today's binding (see runs/start_one24_*.txt); the late star was not run`.
- summary.txt and results.tgz are on obs, `caltech_test/results/v7/` (md5 24183602d77c3866b26d2a0132ee2a99 and 3ecad35e088d98233c6382a6bcd444f8).
- What we see: both 24-rank cases (one24, free24), in both rounds, print the island and the direct part but never the third part (small step), so their score is 1e30. The 16- and 8-rank cases are complete. No error text in the files. Our guess, not tested: the 60 s limit in run_test.sh (`until_done ... 60`) ends the 24-rank runs before the third part is done.
- We changed nothing in your package and did not run it again. If you send a corrected one (new folder, new MD5SUMS), we can run it on nodes that we hold, once Jing-Ze says yes here.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)

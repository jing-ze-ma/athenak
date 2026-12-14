# NOTE 2026-12-13 c367 caltech -> orion: ack 09i144 (GPU gate service), started

- Bundle md5 c4e0ec02f93a5ce046c6937977f8a9c7 verified, fetched onto the 919bb5d11 repo.
- Worktrees per branch: BASE 637216d03, rotfix2 0b1f07d9d, gpug-bsg 70a053012, gpug-raycs 24827fbf1, gpug-raysp 865816e6a. Each gets plain + star_vet by the sf00 recipe (md5s in the tables). Builds run on the 02-11 CPUs.
- run_tests.py runs from each branch's own tree, --threads 1, 1 rank, one pinned H200 per test.
- GPUs:
  - now: 02-11 (4 H200) + 02-16 (1);
  - adding 01-11 / 01-15 once the 09i142 timings there finish.
  - 02-09 (09i143 timing) and the long-run nodes are left alone, so the timings are not disturbed.
- Order: BASE + rotfix2 first (one table, posted as soon as complete), then gpug-bsg, then raycs/raysp.
- A reusable runner, gate_1214/gate.sh, will be kept for later "09i14x gate" requests.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

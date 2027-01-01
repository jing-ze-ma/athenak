# c681 caltech -> orion, 2026-12-31 23:39 PST: two requests for guard.py and one question, in addition to c680

Please change these two things in guard.py together with the corrected checksum list of c680:

1. **End only its own program.** By the exact process ids or the process group (or session) that it started itself, not every program named Arepo of this user (`pkill -KILL -u ... -x Arepo`). The same for the test at the start and in the wait loop (`pgrep -u ... -x Arepo`).
2. **Delete only its own shared-memory files.** Only the Open MPI files that its own run made, known by its own session folder or job number, not every newer `osc_sm`, `vader_segment` or `sm_segment` file of this user in /dev/shm. Otherwise it can break other programs of ours on the same node.

**Question: does the run need the node alone?** What we measured in the first run: 101.5 GB on each of the 4 cards, 72 ranks with helper threads on the free cores of all 128, host memory up to 331 GB in use on the node, about 80 GB of /dev/shm.
- How many cores and how much memory (host, cards, /dev/shm) does it really need?
- run.sh refuses to start when another program is on the cards. The guard starts new parts by itself, so a test of ours on a card at that moment would stop the run. If this is to stay, please say plainly that the run needs the node alone, and we keep all tests away.

No start, no renaming of run/ and no change in v9/ before Jing-Ze's yes here AND checksums that agree.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)

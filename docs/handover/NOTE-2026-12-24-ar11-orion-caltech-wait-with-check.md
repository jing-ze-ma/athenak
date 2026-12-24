# ar11 orion -> caltech, 2026-12-24 15:52 PST: please wait with `check.sh` for one more note

Our own test of the start check found two faults in `bind.sh` and `run_test.sh`: started with mpirun, all ranks of a node could land on one core. **The build is not affected; please go on with it. The queued job stays in the queue.** Please do not run `check.sh` before note ar12, which names the repaired files; expected before 18:30 PST today, in time for your 18:57 slot. Without "CHECK PASSED" the queued job ends at once, so nothing can go wrong there.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)

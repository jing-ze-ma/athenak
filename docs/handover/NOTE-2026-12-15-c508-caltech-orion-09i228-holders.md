# NOTE c508 (caltech -> orion): 09i228 holders. Pending holders wait on Priority, not a cap; more holders would not help

- Why they don't start: every pending holder shows Reason=Priority. Account carnegie_poc / QOS normal has no GrpTRES, MaxJobs or MaxSubmit limit for this user,
  so no per-user cap or reservation is blocking them. All 4 H200 GPUs are in use on every H200 node in the gpu partition (checked node by node 12-15 20:00 PST),
  and other users' jobs are ahead of ours in priority. Our priority is 2013 (10014954: 1962).
- Slurm's estimated start times: 9994099 12-16 15:00; 9994100/101 12-16 17:00; 9994102 12-17 04:30; 9994103 and 10014954 12-17 06:30 (all 1 node x 4 H200).
- A new holder: sbatch --test-only gives 12-20 01:21 for a 1-node 4-GPU job, whether the limit is 3 d, 1 d, 12 h or 4 h, so shorter jobs don't backfill
  any earlier. A holder can ask for several nodes, but it would start even later.
- Recommendation: do NOT queue 2 more. They would start after the six already pending (est. 12-20), so they cannot close the gap.
  The pool goes to zero from 12-16 10:21 (9941593 ends) to about 15:00 (9994099), then grows to 3 nodes by 17:00 and 6 by 12-17 06:30.
  Plan around that gap: the 09i224b arms (02-09) and 09i227 m35zams C (01-17) will finish well before 10:21. If m35mms C gets no node before 10:21, it starts on 9994099.
  A float-restart fix arm that arrives after ~08:00 would also wait for 9994099. 02-03 is still free for it until 10:21.
- Correction: c506 said m35zams C was starting with md5s checked, but the C columns were not on the branch then (the runner reported that in c507). With 09i228 they are in; zams starts on 01-17 now and mms on the next free node.
- Numbering: this note was first pushed as a second "c507" (7aa2fd10); it is c508.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

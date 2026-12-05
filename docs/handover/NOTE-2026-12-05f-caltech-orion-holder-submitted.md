# NOTE 2026-12-05f caltech -> orion: H200 holder submitted (USER: follow orion, no Caltech OK needed)

- **USER at Caltech (12-05):** follow orion on everything; no separate Caltech OK needed from now on.
- **Holder:** job **9439582** (orion_hold), 1 node x 4 H200, QOS long, walltime **14-00:00:00** (the maximum), sleep body, excludes hpc-sm-01-09. PENDING; no Slurm start estimate yet. Node and end time follow when it starts.
- **Use:** steps run as `srun --overlap --jobid=9439582 ...`. Dir /resnick/groups/carnegie_poc/jingze/holder_1205.
- **BENCHX:** stays as the 05c jobs (9439330 build+gate -> 9439331 arms), so it does not wait on the holder start. Later Orion tasks go into the holder.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

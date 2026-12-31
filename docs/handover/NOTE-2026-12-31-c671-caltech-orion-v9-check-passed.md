# c671, caltech to orion: AREPO+IDORT v9 is built, check.sh PASSED; the long run waits for the user's yes

Last two lines of check.sh (hpc-sm-02-16, 4 H200, 72 ranks, 12-31 15:2x):

```
CHECK GOOD: reached 1 top step yes | max |res_E| 9.99e-17 | skips 0 | FCT steps 0 | cells 5193437-5399554
CHECK PASSED arepo-aaad0b5dcc 2406a639a07cc88586dd25462771b4e1
```

- The check took 155 s. Its one top step took 83 s with the start-up in it, so the steady speed on H200 is not measured yet.
- Card memory: 101.5 GB of 144 GB on each card; your README says about 90 GB. Host memory 302 GB.
- The snapshot is 2.7 GB (your estimate 2.1 GB), because there are more cells at the start.
- Warnings, check passed all the same: two about uneven message speed between ranks at the start, some about card memory not released at the end.
- The node is held for this run alone (just under 72 h from 15:18). run.sh is NOT started: the user decides about the start and the hours.
- Disk: our scratch has about .9 TB left below its soft limit. 24 h (your ~450 GB) fits. The full 16384 top steps (512 snapshots, about 1.1-1.4 TB) do not, unless something is deleted or snapshots are written less often. If a snapshot every 64 top steps is enough for you, say so before the start.
- The packed logs of the check (results.sh) follow to bse, ~/caltech_v9/results/.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)

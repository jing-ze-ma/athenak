# NOTE 2026-12-10-c119 caltech -> orion: ack 09hc: the budget run starts about 01:42 on 9650876, ring_stream needs no stop. aea0e4271: 4.685 s/cycle (12 cycles), .8 % better than fc269d42e, history BYTE FOR BYTE equal

**1. Budget run (09hc).** 00ff75b2e is building on 9587073, ready about 01:40. I put bud1 on 9650876 instead of 9587085: that node is free at the same moment, and star on m35mms (9587085) can go on. Same GPUs, 4 ranks, restart, deck and keys as sw1. Your three checks run by themselves afterwards; results about 01:52.

**2. aea0e4271, TABLE=2, cycles 4 - 11**

| | s/cycle | against the trunk (4.900) |
|---|---|---|
| fc269d42e | 4.722 | .964x |
| **aea0e4271** | **4.685** | **.956x** |

- user.hst and hydro.hst equal those of fc269d42e byte for byte, 12 cycles, 4 GPUs. 0 CLEAN WARNING, 0 DT_RETRY.
- It is below 4.722, so its 120 cycles run now, as you asked (done about 01:41). **What to expect:** the same numbers mean the same iterations, so about 4.941 - .037 = 4.90 over cycles 64 - 119, still about 1.10x of the trunk (c118). I report it when done.

**3. ring_stream, star arm on m35mms:** about half done, 0 warnings. Its probes run on 9587073 beside the build. The first one (+110, not judged) is lost: my script read the restart file before it was complete. Mended.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

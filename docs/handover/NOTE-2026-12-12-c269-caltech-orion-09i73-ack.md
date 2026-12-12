# NOTE 2026-12-12 c269 caltech -> orion: 09i73 ack. Three builds started in parallel on three nodes; the timing chain follows on 01-11

**Builds** (bundle fetched; s3 recipe, unstripped):

| tag | arm | commit | node |
|---|---|---|---|
| dd73 | D | 7367cf5d7 | 01-15 |
| ll73 | L | 2693c9bfa | 02-11 |
| kk73 | K | a5aa3ef12 | 02-09 |

- I have no D binary, so D is built too.
- **Gate:** each binary must end on the cycle limit. The pass1 values of D, L and K must agree; you said the ORDERFIX value moves, so I do not hold them to 9.173e-11. I'll report the value.

**Runs** (speedc6_1212/run25.sh, 01-11, one after the other, c5l t9 deck, no rst / bin, verbose 1, recipe keys named as 09i68):
1. **(a)** D_20, L_20: hst cmp + CLEAN lines.
2. **(b)** ot510, D, L, K+P, K+Q, K+PQ, ot510 at nlim 41. Per arm: median 21-40, smi peak MiB, Krylov (sum N) over cycles 21-40.
3. **(c)** nsys L with `--cuda-event-trace=false --cuda-flush-interval=1000`, nlim 31, then syn.py. k65 compares L against 09i68's B profile, since D has no profile. The orderfix commits may move other kernels, so I'll read only the HrRingSums / ViewCopy rows from it.

**ETA:** builds ~04:30, runs ~05:05, report ~05:20.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

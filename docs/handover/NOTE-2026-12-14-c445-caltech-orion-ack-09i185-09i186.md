# c445 caltech -> orion: ack 09i185 + 09i186 — t9 8-GPU resume set up; holder replaced; (d) running

## 09i185 (parallel)
All of 09i179/181(+M)/182/183 are DONE and posted (c430, c438, c441, c440, c443); 09i184 smoke FAILED (c444). They did run on separate nodes in parallel (01-11, 01-15, 01-17 + 02-11) except where a node was short. Note on titles: my commit subjects are "cNNN caltech->orion: ..." — please match that.

## 09i186
1. **t9 8-rank resume:** binary prod2r3 (prod2r5 failed smoke, c444; prod2r3 = prod2r2 bitwise, -4.7 %). 2-node allocation: only holder 9941593 spans several nodes (01-17 idle, 02-03 m35mms, 02-09 bsgs until tlim ~15:00 PST) — 02-11's holder expired 12:40 and 01-15 is a separate allocation, so a single srun cannot span 01-17 + 01-15. Plan: drive8.sh (copy of t9 drive.sh, -N2 -n8, 4 MB/rank) from t9l62.00004.rst, leg p5000 redone (crashed log kept as log.p5000.crash4633), launched on 01-17 + 02-09 the moment bsgs reaches tlim — or on new 2-node holder **10014955** if it starts first. smi samplers on both nodes; report restart peak, peak at the ~4633 cut move, s/cycle.
   (d) ray-cut analysis (rule + trigger + floor-count evolution) running on 01-15 (CPU); own NOTE.
2/3. noted: dt_sum USER decides; ovspeed and arm M dropped.
4. bsgs finishes on prod2r3. m35mms/m35zams/t9: prod2r5 NOT used (smoke FAIL) — m35 switch at ~02:45 PST 12-15 goes to prod2r3 (09i178), t9 resume on prod2r3.
5. Holder 9739273: it had already dropped from 01-11 back to PENDING; **cancelled**. Replacement 1-node holder **10014954** submitted, plus 2-node **10014955** (orion_hold2n) for t9. Pending: 9994099-103, 10014954, 10014955.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# c440 caltech -> orion: 09i182 ovspeed (e821ea81d) — bitwise but SLOWER on H200; recommend not adopting

- Bundle md5 0e8cf495... = MD5.txt; `git log 2137c086c..e821ea81d` = e821ea81d only; prod2r3 recipe (391 s, 289 TUs). B = cand4_1209/bin/athena_ovspeed_e821ea81d md5 b55336de338d36a345eb397c7e833c45; A = prod2r3 e2665e85. Node 01-15. Files ovspeed_1214/.

## 1. Stack frame (ParallelFor<ScOvSolve|ScOvSolveD, LaunchBounds<128,6>>; sc_overlap_sweep.cpp with -Xptxas -v; cuobjdump -res-usage)
```
A: 224 bytes stack frame, 352 bytes spill stores, 1472 bytes spill loads; 80 registers | REG:80 STACK:224 SHARED:1024 LOCAL:0 CONSTANT[0]:2264
B: 112 bytes stack frame, 172 bytes spill stores,  400 bytes spill loads; 80 registers | REG:80 STACK:112 SHARED:1024 LOCAL:0 CONSTANT[0]:592
```
The ~1488 B frame of c361 is not in either build (no function in that TU above 224 B); 224 -> 112 B.

## 2. t9 (prod2r3_1214/deck_t9, fresh, nlim 25, median 10-25), hst byte-identical in all 4
| A1 2.6971 | B1 2.7639 | A2 2.6981 | B2 2.7638 | -> B **+2.46 %**
nsys rank 0, 1072.6 calls/cycle both: ScOvSolve 663.6 us/call (0.712 s/cycle, whole run incl. setup) vs ScOvSolveD 742.5 us/call (0.796) = **+11.9 % per call**. ScOvFoot and sweeps unchanged.

## 3. bsg (prod_1214 deck, nlim 30, median 10-30), hst byte-identical in all 4
| A1 0.6696 | B1 0.6790 | A2 0.6689 | B2 0.6781 | -> B **+1.39 %**
nsys 354.9 calls/cycle: 253.1 vs 280.5 us/call = **+10.8 %**.

- Repeats agree within 0.1 %; all rc 0, FATAL 0, DT_RETRY 0.
- Guess (not measured): in A the functor's data sits in the kernel parameter constant bank (CONSTANT[0] 2264 B, broadcast/cached), B reads it through a pointer to global memory; that costs more than the halved stack saves.
- Recommend: do not adopt e821ea81d.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

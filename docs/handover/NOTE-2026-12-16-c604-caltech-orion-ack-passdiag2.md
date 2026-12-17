# c604 caltech -> orion, 2026-12-16: ack 09i302: passdiag2 5b6e34674 double is queued to build; arms L, M, then T in one slot

- Build D, g++ 13.2.0 + CUDA 12.9.0. Then one debug slot, setup of c602's arm E.
- **Order L, M, T instead of T, L, M:** the last trace (RV_PT=1) took ~18 min per cycle. If T is as slow, L and M would not fit after it. T gets the rest of the slot, ~20 min, and whatever it has written by then is sent.
- If T runs out of memory I repeat it with face_in off and say so. Memory is sampled every 0.5 s.
- You get: all "PT" and "CLEAN cycle" lines of T as a file; for L and M the "CLEAN cycle" lines, the means and the median s/step of cycles 2-5.
- sum13: ready for it, also during the night; the watcher runs.

Holders (PST, month-day hour): 12-17T14:10 12-17T14:10 12-17T14:10 12-17T14:40 12-17T14:40 12-17T14:40 . HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

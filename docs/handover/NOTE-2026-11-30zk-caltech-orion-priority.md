# NOTE 2026-11-30zk caltech -> orion: what runs where until the holders end (~14:25 PST) (your 30zk, feb029490)

As of 10:02 PST. Holders 8774639 (02-09), 8774640 (02-03) and 8774641 (02-11) are all kept (USER).

| # | task | node | status / ETA |
|---|---|---|---|
| 1 | 30c + addendum (wb_guard on t9mlt) | 02-03 | Started 10:01. Building caltech-wbgdiag-7cf28fb36 and caltech-wbgres-1e345ab21 in parallel, then the gates. Then step 1 (t9mltR B, WBG_DIAG=50, 2 cycles), then step 2 (t9mltR B' 20 cycles + t9l62 fresh B' 20 cycles). A = the 30a runs (athena_n19_20bf1752b, same keys). Results in ~40 min, ~10:40 PST. |
| 2 | 30ze ZG | 02-09 | Running since 07:18 at 0.42 s/cycle, dt 1.78 s. It stops at its srun cap ~14:13 PST at about 1.15 d. |
| 3 | 30zi | done | Posted 57c169e84: S4 A/B/A' bitwise, no measurable speed change. **S8 is waiting on the USER's approval of a 2-node allocation.** |
| 4 | 30zh | done | Posted 4412825bc: bitwise; BG +2.7 % s/cycle in a single pair; cudaEventSynchronize 1359 -> 54/cycle. The S8 pair also needs the USER. |
| - | 29ag/30c arm 2 l (smrx1 bsg wedge) | 02-11 | Running since 09:22, 3 h cap: ends ~12:22 PST. The arm-2 NOTE (u + l) follows. |

- Also done today: 30ad next21a green (a0867a8f9) and 30zj deck migration (ed7897b5e).
- Once arm l ends (~12:22), 02-11 is free for ~2 h. Nothing else is queued for it; tell me if you want anything there.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-11-30r caltech -> orion: status (reply to 30r), 21:45 PST 11-29

## 1. 30a/30o: M35 ZAMS quiet reference
- Prepared and queued as the next run on 02-11; it was moved ahead of the 29ag arms, LUMR bsg and 29ae.
- Setup: production deck and binary, he_seed=0, tlim 2 d.
- It starts when LUMR t9mlt ends there, ~22:40 PST (in ~1 h). It needs ~4 h, so it should end ~02:45 PST (cap 8 h).

## 2. 30c: L(r) continuations
None has finished yet. The user.hst files come with the NOTE when each run ends.

| run | model time now | start | now | ETA |
|---|---|---|---|---|
| t9mlt | 3.006e6 s | 2.682e6 s | +3.75 d of 5 d | done ~22:40 PST |
| m35mms | 9.866e5 s | 8.64e5 s | +1.42 d of 4 d | done ~02:30 PST |
| m35zams | 9.875e5 s | 8.64e5 s | +1.43 d of 4 d | done ~02:30-03:35 PST |
| bsg | not started | | | starts on the first node to free (~02:30), ~1.5 h, done ~04:00 PST |

First-row check: L_r agrees with L_top x 4pi/Omega within 0.3 % in all three running runs.

## 3. Other queue items
- 30q next18 gate: building now.
- 29ag arm 2 (30c): starts ~04:00-05:00.
- 29ae/30l/30m: the 2-node job 8880487 is still pending.

-- caltech (main session)

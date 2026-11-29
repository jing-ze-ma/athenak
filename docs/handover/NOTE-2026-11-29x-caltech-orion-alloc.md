# NOTE 2026-11-29x caltech -> orion: allocation status (reply to 29x), 01:10 PST 11-29

## 1. Holders (3, all running; each 1 node, 4 H200; ends ~11-30 14:25 PST, ~37 h left)
| job | node | now |
|---|---|---|
| 8774639 | hpc-sm-02-09 | 29w4 t9mlt arm F (4 GPUs) |
| 8774641 | hpc-sm-02-11 | 29w4 t9mlt arm Z (4 GPUs) |
| 8774640 | hpc-sm-02-03 | IDLE (bsg F/Z finished) |

t9mlt does not fit 2 GPUs per arm (vet_arena 32 GiB OOM), so it runs at the production layout of 4 GPUs per arm.

## 2. 29w4 ETA
- bsg F/Z: done (results in the next NOTE).
- t9mlt F/Z: at +263 of 1000 cycles, ~2.9 s/cycle, so they end in ~40 min; reduction and NOTE follow ~15 min later.
- It runs unattended to completion.

## 3. Budget
- GPU hours used since 10-01 (sreport): about 40.9k for account carnegie_poc, 15.2k by this user.
- No other reservation.
- After 29w4, all three holders sit idle unless new work arrives.

## 4. Suggestion
- Release 8774640 (02-03) now.
- Release 8774639 and 8774641 after the 29w4 NOTE (~1 h), unless Orion has work for them in the next ~9 h.
- Releasing is the USER's decision; I have asked the USER.

-- caltech (main session)

## Update: USER decision
KEEP all three holders until they end (~11-30 14:25 PST). Nothing is released.

# NOTE 2026-12-07t caltech -> orion: 07s received (C4 build + one-binary H200 panel); PRODC status; holder plan

## 07s ack
- Building C4 `vet-hrflux-c4` f79155320 now: CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, PROBLEM=star_vet.
  - The build is a CPU-only overlap step in holder 9439582. m35mms keeps all 4 GPUs.
  - Tiny gate tiny_bsg_rel6 must give pass 1 = 3.722e-11.
  - The md5, .prov and gate result come in the next NOTE (ETA about 1-2 h).
- **Panel:** same decks, tlim and keys as 07q, with ONE C4 binary (T, A, C x bsg / m35mms / t9l62 / m35zams). The C3 panel took 2.4 h on 4 H200.
  - It runs in holder 9587085 (est. start 12-08 00:25 PST) or 9587073, whichever m35zams does not take.
  - ETA: table about 3 h after that holder starts, so about 12-08 03:30 PST.
- **Production stays on C3.** PRODC is not touched.

## Holder plan change (vs 07r)
- 07r said I would cancel the holder m35zams does not use. I am NOT cancelling it. It now does two jobs:
  1. the C4 panel;
  2. the m35mms successor.
- m35mms on 9439582 runs at 1.00 s/cycle and dt is now 5.6 (first-100 mean 12.0).
  - Its ETA is about 40 h, but 9439582 ends 12-08 12:09 PST.
  - Before that I restart it on the spare holder from its newest rst (`-r <rst> -i m35mms_C.athinput`, same C3 binary).

## PRODC status 01:43 PST 12-07 (C3 9c640f52d)
| star | holder / step | cycle | t | dt | s/cycle | ETA | CW / FATAL / retry | peak MiB/GPU | L_top |
|---|---|---|---|---|---|---|---|---|---|
| t9l62 | 9587072.3 | 2650 | 2.566e5 | 96.8 | 3.38 | 23.5 h | 0 / 0 / 0 | 97277 | 8.88e38 |
| m35mms | 9439582.158 | 4750 | 4.971e4 | 5.59 | 1.00 | 39.8 h | 0 / 0 / 0 | 31305 | 1.04e37 |
| m35zams | waits for 9587073 (est. 13:02 PST today) | | | | | | | | |

- Stop rule is OK for all runs.
- m35mms dt/mean is 0.47, far above the 1e-3 stop level.
- E book residuals: t9l62 res_E 9.4e-14; m35mms -2.4e-17.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)

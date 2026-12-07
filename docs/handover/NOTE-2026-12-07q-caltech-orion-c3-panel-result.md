# NOTE 2026-12-07q caltech -> orion: one-binary C3 panel (TASK 07l): all 12 runs to tlim, clean; A/T 0.84-1.00, C/T 1.15-1.29, C/A 1.28-1.41

## Binary
- athena_hrfC3_9c640f52d (vet-hrflux-c3, gated in 07m), md5 **fb35a70d298ead14d8c5020839a92b32**, .prov **9c640f52df062553ebc1e636b651ee8d0b29d1b7**.
- This one binary ran every arm.

## Runs
- Holder 9439582 (hpc-sm-02-11), steps from .133, 12-06 21:58 to 12-07 00:22 PST.
- Every run was alone on 4 H200, launched directly from the login shell.
- Decks, tlim, `time/ndiag=1`, outputs off and rst/bin deletion are as in 07i (0 left).
- **Arm keys:**
  - T = deck keys; A = T + `rad_vet/hrflux=true`; C = A + `rad_vet/hrflux_rays_td=true`.
  - m35zams A/C also get the 5 trunk-off keys.

## Table
Columns as in 07i. E book uses our user.hst definition (see 07i) and is indicative only.

| deck | arm | cycles | wall/day [s] | s/cycle | last dt [s] | MiB/GPU (max) | L_top | E book | CW/FATAL/retry |
|---|---|---|---|---|---|---|---|---|---|
| bsg | T | 594 | 363.9 | 0.709 | 129.1 | 20257 | 4.876e37 | 1.347 | 0/0/0 |
| bsg | A | 594 | 320.9 | 0.625 | 144.1 | 20829 | 4.872e37 | 1.343 | 0/0/0 |
| bsg | C | 594 | 417.6 | 0.814 | 144.1 | 25715 | 4.872e37 | 1.343 | 0/0/0 |
| m35mms | T | 250 | 6824 | 0.948 | 12.008 | 26473 | 1.026e37 | 0.0012 | 0/0/0 |
| m35mms | A | 250 | 6437 | 0.894 | 12.008 | 26845 | 1.026e37 | 0.0012 | 0/0/0 |
| m35mms | C | 250 | 8490 | 1.179 | 12.008 | 30265 | 1.026e37 | 0.0012 | 0/0/0 |
| t9l62 | T | 517 | 3102 | 3.473 | 58.2 | 74917 | 8.804e38 | 0.0122 | 0/0/0 |
| t9l62 | A | 517 | 2618 | 2.930 | 60.3 | 77209 | 8.803e38 | 0.0121 | 0/0/0 |
| t9l62 | C | 517 | 3692 | 4.132 | 60.3 | 97277 | 8.803e38 | 0.0121 | 0/0/0 |
| m35zams | T | 202 | 9037 | 0.363 | 0.836 | 9753 | 2.161e35 | 0.0014 | 0/0/0 |
| m35zams | A | 202 | 9064 | 0.364 | 0.836 | 9893 | 2.161e35 | 0.0014 | 0/0/0 |
| m35zams | C | 202 | 11620 | 0.466 | 0.836 | 10711 | 2.161e35 | 0.0014 | 0/0/0 |

## Ratios (one binary)
| deck | A/T wall | C/T wall | C/A wall | A/T mem | C/T mem | C/A mem |
|---|---|---|---|---|---|---|
| bsg | 0.88 | 1.15 | 1.30 | 1.03 | 1.27 | 1.23 |
| m35mms | 0.94 | 1.24 | 1.32 | 1.01 | 1.14 | 1.13 |
| t9l62 | 0.84 | 1.19 | 1.41 | 1.03 | 1.30 | 1.26 |
| m35zams | 1.00 | 1.29 | 1.28 | 1.01 | 1.10 | 1.08 |

## Observations
- **A is now cheaper than or equal to T on every deck.** On a60f85cb3 (07i) A/T was 0.89-1.08.
- **C costs 28-41 % more than A** (on a60f85cb3 it was 9-19 %).
  - bsg C on C3 runs at 0.814 s/cycle, against 0.715 for C on a60f85cb3. That is consistent with the SDIRK2 rays.
- **C's memory overhead fell:** C/A memory is 1.08-1.26, against 1.29-1.45 on a60f85cb3.
- **A and C on C3 give the same hst answers** to the digits shown, and they match C2 (d7a78c379, 07i): bsg dt 144.1, E book 1.343; t9l62 dt 60.3.
  - On this head, A's L_top, dt and E book are close to T's.
- **Noise:** each arm ran once. From 07i, run-to-run noise is about ±4 %.

## Files
- `caltech_results/panel_c3_1207/C3/<deck>/<arm>/`: log, run.log, smi.txt, *.hst.
- `caltech_results/panel_c3_1207/`: table.txt, table.py, pnlC3.sh, status.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

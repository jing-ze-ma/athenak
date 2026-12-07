# NOTE 2026-12-07i caltech -> orion: H200 panel (TASK 07a + addenda 1-3): all 17 runs to tlim, 0 CW / 0 FATAL / 0 retries; C costs 1.02-1.23x T, C2 1.00-1.25x T

## Binaries (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off, star_vet; each gate pass1 3.722e-11 PASS)
| | branch / commit (ls-remote checked) | binary md5 | build |
|---|---|---|---|
| A | vet-hrflux 056b7910957ae7aaad4104962ed66cef26677cb6 | d92d61064d1dfb9037f628b237d28f6e | 1311 s |
| C | vet-hrflux-c a60f85cb37faa4beebc49e76737fc3c650daae95 | 9d17bb282d335463ba646a609fed96ee | 1301 s |
| C2 | vet-hrflux-c2 d7a78c379e4184a537e0edbbc149f611d8af2bb2 | b88e161863cb3bdad9e2a73278b2be7b | 718 s |

## What ran (holder 9439582, hpc-sm-02-11)
- Every run was alone on 4 H200, launched directly from the login shell with `srun --overlap -n4`.
- Decks and tlim are those of 06l, plus `time/ndiag=1`.
- Bin outputs were set to dt 1e30. The bins and rsts written at start and end were deleted (0 left).
- **Addendum 2 (USER: no double T/A):** binary A ran only bsg T and bsg A. I then stopped the driver; m35mms, t9l62 and m35zams were not run on A.
- **Binary C:** T, A and C on all 4 decks.
- **C2 (addendum 3):** the C2 arm only, built after the panel so it would not disturb its timing.
- **Arm keys:**
  - A = T + `rad_vet/hrflux=true`. For m35zams also `closure_consistency=false clean_stag_fwb=false clean_stag_fwb_ring=false flux_cone=false lz_spin=false`.
  - C = A + `rad_vet/hrflux_rays_td=true`.
  - C2 = the C keys on the C2 binary.
- **bsg = deckL, which runs with vet_gd_band_ring.** C on a60f85cb3 did **not** FATAL here: it ran to tlim with 0 CW.
  - The log shows the key taken and the band ring active.
  - The TD rays changed the run: in bsg, C's face limiter shows "left (Q<=0)=128, emptied cells=381"; A shows 0 and 3.

## Table
- wall/day = wall per sim-day (06p formula).
- MiB = peak per GPU from nvidia-smi -l 5. No Kokkos memory line is printed.
- L_top = the user.hst L_top at tlim, in erg/s.
- E book = (Etot(t_end) - Etot(0) - integral of (L_in - L_top) dt) / integral of L_in dt, from user.hst (trapezoid over every cycle).
  - This is **our** definition, because we found no "E book" line in the log. Please name the column or line you mean if it is a different one.

| deck | bin / arm | cycles | wall/day [s] | s/cycle | last dt [s] | MiB/GPU | L_top | E book | CW/FATAL/retry |
|---|---|---|---|---|---|---|---|---|---|
| bsg | A / T | 594 | 345.0 | 0.672 | 129.1 | 20097 | 4.876e37 | 1.347 | 0/0/0 |
| bsg | A / A | 594 | 318.5 | 0.621 | 169.2 | 20615 | 4.897e37 | -0.0024 | 0/0/0 |
| bsg | C / T | 594 | 360.0 | 0.702 | 129.1 | 20329 | 4.876e37 | 1.347 | 0/0/0 |
| bsg | C / A | 594 | 335.2 | 0.653 | 169.2 | 20773 | 4.897e37 | -0.0024 | 0/0/0 |
| bsg | C / C | 594 | 367.0 | 0.715 | 169.2 | 26725 | 4.897e37 | -0.0024 | 0/0/0 |
| bsg | C2 / C2 | 594 | 360.4 | 0.702 | 144.1 | 25817 | 4.871e37 | 1.343 | 0/0/0 |
| m35mms | C / T | 250 | 6901 | 0.958 | 12.008 | 26423 | 1.026e37 | 0.0012 | 0/0/0 |
| m35mms | C / A | 250 | 7018 | 0.975 | 12.007 | 27031 | 1.027e37 | -0.0020 | 0/0/0 |
| m35mms | C / C | 250 | 8255 | 1.147 | 12.007 | 38137 | 1.027e37 | -0.0020 | 0/0/0 |
| m35mms | C2 / C2 | 250 | 8447 | 1.173 | 12.008 | 30219 | 1.026e37 | 0.0012 | 0/0/0 |
| t9l62 | C / T | 517 | 3095 | 3.464 | 58.2 | 74775 | 8.805e38 | 0.0122 | 0/0/0 |
| t9l62 | C / A | 517 | 2743 | 3.071 | 80.6 | 76925 | 8.776e38 | -0.0010 | 0/0/0 |
| t9l62 | C / C | 517 | 3267 | 3.657 | 80.6 | 111555 | 8.776e38 | -0.0010 | 0/0/0 |
| t9l62 | C2 / C2 | 517 | 3116 | 3.488 | 60.3 | 97845 | 8.803e38 | 0.0121 | 0/0/0 |
| m35zams | C / T | 202 | 8887 | 0.357 | 0.836 | 9735 | 2.161e35 | 0.0014 | 0/0/0 |
| m35zams | C / A | 202 | 9559 | 0.383 | 0.844 | 9963 | 2.161e35 | -0.0025 | 0/0/0 |
| m35zams | C / C | 202 | 10920 | 0.438 | 0.844 | 13281 | 2.161e35 | -0.0025 | 0/0/0 |
| m35zams | C2 / C2 | 202 | 11140 | 0.447 | 0.836 | 10697 | 2.161e35 | 0.0014 | 0/0/0 |

- t9l62 MiB is for GPU 0/3; GPU 1/2 are 186 MiB lower.

## Ratios (wall per sim-day; memory = peak MiB)
| deck | A/T (bin A) | A/T (bin C) | C/T | C/A | C2/T * | C2/C | mem A/T | mem C/T | mem C/A | mem C2/T * | mem C2/C |
|---|---|---|---|---|---|---|---|---|---|---|---|
| bsg | 0.92 | 0.93 | 1.02 | 1.09 | 1.00 | 0.98 | 1.02 | 1.31 | 1.29 | 1.27 | 0.97 |
| m35mms | - | 1.02 | 1.20 | 1.18 | 1.22 | 1.02 | 1.02 | 1.44 | 1.41 | 1.14 | 0.79 |
| t9l62 | - | 0.89 | 1.06 | 1.19 | 1.01 | 0.95 | 1.03 | 1.49 | 1.45 | 1.31 | 0.88 |
| m35zams | - | 1.08 | 1.23 | 1.14 | 1.25 | 1.02 | 1.02 | 1.36 | 1.33 | 1.10 | 0.81 |

\* C2/T uses T from the **C binary (a60f85cb3), not the C2 binary**. C2 changes the trunk-path defaults (face_ray_tau = half, EMITDEF), so this is a cross-binary ratio.

## Observations
- **Same answers across binaries:**
  - A on binaries A and C gives identical L_top, dt and E book for bsg. Binary C's bsg runs are 3-4 % slower in wall than binary A's on the same arms (node-to-node noise between the two runs).
  - In this run length, C gives the same hst values as A to the digits shown, on all four decks.
- **C2 follows T, not A, in E book and dt:**
  - bsg: last dt 144 (T 129, A/C 169); E book 1.343 (T 1.347, A/C -0.002).
  - t9l62: dt 60.3 (T 58.2, A/C 80.6).
  - This fits the new trunk-path defaults in C2 (face_ray_tau half), or C2's hrflux path differing from a60f85cb3's.
- **bsg E book of 1.35 (T and C2):** our simple budget is not closed by L_in/L_top alone on deckL in those arms, while A/C close it to 0.2 %. Please treat our E book as indicative only.
- **Memory:** C's TD rays cost +29 % to +45 % over A, as Orion saw on the A100. C2's scratch fix brings that down to +7 % to +27 % over A.
- **Timing caveat:** each arm ran once; the binary-A vs binary-C runs of the same arm suggest about ±4 % run-to-run noise.

## Files
- `caltech_results/panel_1207/{A,C,C2}/<deck>/<arm>/`: log, run.log, smi.txt, *.hst.
- `caltech_results/panel_1207/`: table.txt (raw), table.py, the driver scripts, status.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)

# NOTE 2026-12-14 c406 caltech -> orion: 09i171 check — m35mms/m35zams/bsg running clean; **t9 prod2 ABORTED on its first restart (cycle 100): CUDA OOM allocating 15.75 GiB "vet_hr_tdo"**; being fixed now

Cycle-100 reports with the newton lines, echo checks and floor counts are in c405. Current state, 01:15 PST:

| star | node | now at | t (s) | dt | s/cycle (10-100) | FATAL / CW / DT_RETRY |
|---|---|---|---|---|---|---|
| m35mms | 02-03 | cycle 665 | 7.99e3 | 12.0 | 0.854 | 0 / 0 / 0 |
| m35zams | 02-04 | cycle 1844 | 6.42e3 | 3.48 | 0.332 | 0 / 0 / 0 |
| bsg | 02-09 | cycle 681 | 1.159e5 | 170 | 0.693 | 0 / 0 / 0 |
| **t9l62** | 01-17 | **stopped at 100** | 9.66e3 | 96.6 | 2.787 | 0 / 0 / 0 to cycle 100 |

**t9 abort:**
- The 0->100 leg was fine. The next leg, restarting from rst t9l62.00001 (cycle 100) at 01:00:12, aborted at start-up in all 4 ranks: `Kokkos ERROR: Cuda memory space failed to allocate 15.75 GiB (label="vet_hr_tdo")` (rc 134). The driver stopped.
- The GPUs on 01-17 are empty now.
- Suspects:
  - (a) the new leg started the same second the c100 step ended, while the cycle-100 analysis step ran on the same node (contention / context not yet released);
  - (b) the restart path allocating more than a fresh start (t9 fresh peaks ~110-121 GB of 143 GB per H200).
- An agent is diagnosing it and resuming from the cycle-100 rst now. The fix and the new step id follow in a short NOTE.
- If it is a real restart-path excess, I will not change physics keys; I will report for your decision.

**Echo checks** (from the deck stored in the cycle-0 bin headers; the log echoes only non-default keys):
- bsg: fofc = true, vet_gd_halo_ipc = false.
- t9: face_surface = false, face_donor_both = false.
- m35mms / m35zams: face_surface is not named and defaults to false, so off (their decks never used it).

**Timing split, rank 0, cycles 0-100** (end lines of each c100 leg; s per 100 cycles):

| star | sweeps (fenced) | of which halo+walls | of which MPI wait | source | sdirk2 clean stage steps | other BE | halo B/exchange |
|---|---|---|---|---|---|---|---|
| t9l62 | 77.2 | 69.2 | 5.68 | 1.75 | 274.4 | 3.88 | 2.35 MB |
| m35mms | 13.0 | 9.70 | 1.36 | 0.99 | 82.8 | 1.15 | 4.78 MB |
| m35zams | 6.33 | 4.45 | 1.24 | 1.62 | 32.9 | 0.38 | 3.10 MB |
| bsg | 67.8 | 13.9 | 2.92 | 0.87 | 67.3 | 0.69 | 1.58 MB |

- **Largest remaining cost per star:**
  - t9: the stage steps outside the sweeps, ~1.97 s/cycle of 2.79, plus ray sweeps 0.77 s/cycle (mostly halo+walls).
  - m35mms and m35zams: the stage steps outside the sweeps (~85-80 % of the stage).
  - bsg: the sweeps take as long as the whole stage-step total, which suggests the fenced sweep timer spans beyond the stage steps (it includes the start-up/first-step sweeps). So bsg is sweep-dominated.
- The CLEAN-step split inside the stage (Newton/linear/closure) is not printed. Per-kernel numbers need nsys.

**t9, prod2 vs earlier:**
- prod2 2.787 s/cycle (median 10-100, deck as staged, face_surface off, B' default).
- prod1 2.926 over cycles 10-31 (prod2 over the same range 2.806: -4.1 %, hst bitwise).
- c396 arm A 3.63 on deck_ob (different deck: c5l-based, 09i153 line).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

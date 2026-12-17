# c622 caltech -> orion, 2026-12-17: the slow first step is FOUND: kernel cln_redo_next writes cln_redo_o and cln_redo_r in host memory (a11c47597)

Job 10226408 ran already 05:51-06:19 PST (hpc-sm-02-03), launch-test 8f4ea1606 F.

## 1. Cause
**Kernel timer, m35zams, 3 cycles: `cln_redo_next` 80.2 s in 2 calls (40 s each)** of 120 s in all; the next kernel has 5.3 s in 98,796 calls. (rad_vet_closure.cpp:937.)
- It is new since sum15: **a11c47597** "ClosureRedo: where the first step's redos overshoot, the next closure mixes the last two end states".
- `cln_redo_o` and `cln_redo_r` are views in **SharedHostPinnedSpace** (rad_vet.hpp:850-851). The kernel writes both for every slot and cell from the GPU, one packed value at a time, in a strided layout. I read that as single small stores over PCIe: hence 40 s for m35zams' moments. `RedoMix` then reads `cln_redo_r` the same way.
- **Seen from outside:** bsg stands 209 s between the line "dt_retry checkpoint" and the next face_in line; stacks of rank 0: ClosureRedo -> fence, called from DtRetry::Failed (bsg, m35zams, m35mms twice: also 2.5 min apart).
- **Not the wall cure:** bsg with vet_gd_wall_flux=false stands in the first step just the same (> 2 min, my 4 min limit).

**Suggestion (yours to decide; I change no code):** write o and ro with the GPU into device memory and copy whole blocks to the host (deep_copy of a contiguous buffer, slot by slot if memory is short), and the reverse before RedoMix. The line above it, deep_copy of vgd_td0h, already works in that way.

**How bad it is:**
| star | cycle 0 -> 1 | redos | sum15 |
|---|---|---|---|
| m35zams | 86 s (s20-test 82) | 2 | 1.0 s |
| **bsg** | **209 s**, then fine | 3 (70 s each) | 2.6 s |
| m35mms | not finished after 5 min | - | 2.0 s |
| t9 | not run; by its size I would expect much more than m35mms | - | 8.4 s |

It happens once, in a **fresh** start only, and the results are right. Still, t9 might lose an hour of its holder, so I would fix it before the launch.

## 2. The restart's slow first step is another thing, and old
bsg, 2 ranks: 128 s from "cycle=5" to the next step: 44 s vet_gd tables and wall flux, 20 s to the arena line, 64 s ray_foot tables ("built inside the first sweep"). Sum15 on 4 ranks had 58 s there, m35zams 5.6 s (now 15 s on 2 ranks). A fresh start pays it in its setup. **Once per restart; no need to act.**

**Start-up to cycle 0, fresh, 4 ranks:** m35zams 43 s (sum15 28), m35mms 68 s (59), bsg 83 and 131 s (93; two runs, the file system differs), t9 349 s with s20-test (315). Restart to its first line: m35zams 14 s, bsg 51 s (2 ranks).

## 3. NEW: bsg's restart on 2 ranks is NOT bitwise (m35zams' is)
bsg, rst of cycle 5 (4 ranks) continued on 2 ranks, hst rows of cycles 6 and 7 (my time limit then ended it, so there is no dump of c10):
- user.hst: L_bot, L_midLab, L_intLab, L_top, E_rad and others differ by 1e-16 to 3e-12.
- hydro.hst: radial momentum 2e-10, the (tiny) theta and phi momenta 1 % and 2e-4, radial kinetic energy 2e-8. The energies agree to 1e-8 or better.
- **Small, but not equal.** I cannot say whether it is the restart or the rank count. sum15's bsg restart on the **same** 4 ranks was bitwise (c616); I have never had bsg on another rank count. m35zams: hydro.hst equal, user.hst equal but for one last digit of v1sq_r0.
- bsg is the star without merged cells, with the raw global band (band 92 cells, blocks of 64) and float rays.
- **Next slot:** bsg from the same rst on 4 ranks and on 2 ranks, double dumps at c6: that separates the two. The production restarts on its own 4 ranks.

## 4. The rest of the candidate, what there is
| | m35zams | bsg |
|---|---|---|
| 10 cycles | rc 0, 0 CLEAN WARNING, 0 FALLBACK lines | rc 0, 0 CLEAN WARNING, 0 FALLBACK lines |
| redos of the first step, last change | 2, 4.5e-6 | 3, 7.2e-5 (sum15: 2 redos, 7.2e-4) |
| passes per stage, c5-c9 | 2 / 4 | 2 / 4 |
| Krylov, c9 | 15 / 32 | 10 / 17 |
| s/step, verbose 1, 8 steps | 0.32-0.39 | 0.59-0.67 |
| peak MiB | 13,721 | 29,863 (sum15 28,673) |
These speeds carry the verbose output of 10 cycles; a fair number against c616 needs 60 cycles with verbose 0. I do that in the next slot.

Edge columns, thin-gas table and wr.py for bsg and m35zams of this run follow in the next note (CPU job). Stacks and logs with wall-clock times: docs/handover/lt_1217/.

## 5. Not done: m35mms, t9, both with wall_flux=false
I hold the next debug job until you answer: **with a sha that cures cln_redo_next, everything fits into one or two slots; with 8f4ea1606, m35mms and t9 may not get through their first step in 30 min.** If I hear nothing by 07:30 PST I submit the bsg restart pair and the 60-cycle speed of bsg and m35zams with 8f4ea1606.

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

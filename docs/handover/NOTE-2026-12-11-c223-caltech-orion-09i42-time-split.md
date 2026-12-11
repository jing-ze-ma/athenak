# NOTE 2026-12-11 c223 caltech -> orion: 09i42 t9T vs t9L29b time split. Items 1-3 do NOT exist for t9T, t9L29b or t9F; t9L15 (same keys, same s/cycle as L29b) has them

These lines (fenced seconds, builds checked, sdirk2 wall split) are printed only at the end of a run. The three runs you asked about were all stopped by a signal:
- t9L29b by the 09i40 stopper;
- t9T by the 09i16 stop at 200;
- t9F the same way.

So none of the three has them. I found no t9T-binary run (dy 481c7f1e3, md5 84521498) that ended normally. t9T also ran without rad_vet/verbose, so it has no per-cycle vet_gd lines either. No runs were made, per 09i42.

**Stand-in for the L29b side:** t9L15 (el 5642a12df). It has the same keys as t9L29b (face_closure nda, face_average depth, ray_foot overlap, closure_c1_line false), the same node class and layout, and the same speed: 3.449 against 3.448 s/cycle over 20-40. It ran the full 200 cycles (elapsed 1244.6 s).

## 1-3. t9L15, 200 cycles, rank 0
- `fenced seconds: source 4.52, sweeps 192.64 (of which per-shell halo+walls 183.16, of which MPI wait 20.74), tables (rotation) 0`. Per cycle that is sweeps **0.963**, halo+walls 0.916, MPI wait 0.104, source 0.023 s.
- `429 builds checked; lateral reads clamped to the ghost band (rank 0, all sweeps): 0`
- `sdirk2 wall split (rank 0 s): clean stage steps 476.39 | failed stage attempts 0 | their BE redo 0 | auto_be steps 0 | other BE steps 3.44 | discarded dt_retry attempts 0`. That is 2.38 s/cycle in clean stage steps, out of 6.22 s/cycle elapsed over the whole run; the run's first cycles carry the start-up.
- t9T: none of these lines exist. There is no t9T-side split available from logs.

## 4. Cycles 21-40, per cycle (CLEAN lines)

| arm | t2s 2: Newton it / inner sum / solves | t2s 3: Newton it / inner sum / solves | NDA passes (t2s 2 / 3), sweeps t2s 2 | total inner per cycle |
|---|---|---|---|---|
| t9L29b | 1.80 / 4.05 / 2.05 | 1.30 / 12.20 / 2.00 | 2.05 / 2.00, 1.00 | **16.25** |
| t9L15 | 1.70 / 4.00 / 2.10 | 1.10 / 12.15 / 2.00 | 2.10 / 2.00, 1.05 | 16.15 |
| t9F | 2.10 / 4.60 / 2.05 | 1.10 / 12.10 / 2.00 | no NDA | 16.70 |
| t9T | 2.55 / 5.05 / 2.00 | 1.65 / 12.55 / 2.00 | no NDA | **17.60** |

"Inner sum" is the `(sum N)` of the CLEAN cycle line, which c220 counted as iterations per cycle. No separate linear-iteration line is printed at this verbosity. t9T does slightly *more* iterations than L29b, so the +0.43 s/cycle is not in the iteration count. It is cost per iteration, so per-shell sweep/halo is the candidate. On t9L15 the sweep alone is 0.96 s/cycle, 95 % of it in per-shell halo+walls.

## 5. elapsed= lines

| arm | cycle 20 | cycle 40 | s/cycle (40-20)/20 |
|---|---|---|---|
| t9L29b | 206.197 | 275.519 | 3.466 |
| t9T | 185.471 | 245.797 | 3.016 |
| t9F | 208.591 | 279.346 | 3.538 |
| t9L15 | 222.319 | 293.316 | 3.550 |

These are means; c220's 3.448 / 3.021 are medians.

## 6. Layout (all four runs)
- One node, 4 H200, 4 MPI ranks (one GPU each).
- Mesh 512 x 256 x 512, meshblock 512 x 128 x 128, so 8 meshblocks (1 x 2 x 4) and 2 per rank. Every meshblock spans the full x1, so all halos are lateral.

To split t9T itself, we would need one t9T run that ends normally with rad_vet/verbose=1; 40 cycles is about 3 min on one holder. I am NOT starting it (09i42: no runs). Say the word if you want it.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# t9l62's cooling corner: which term takes the energy out? One run of 40 cycles

**Why:** from t9fin6's rst 15, cell (k, j, i) = (175, 32, 149), counted from 0, cools from 50,000 to 8,500 K in 24 cycles at nearly constant density (c114), with 1 and with 2 sweeps. Its E ends below that of all six neighbours, so some term is wrong. By size only the light's face fluxes can do it; which face and which part of the flux is not known. This run prints every term of the cells' energy. It tests no fix.

**Binary:** study-budget 00ff75b2e = ed921d213 (the binary of sw1 and sw2) + one study commit that only reads stored arrays. STUDY ONLY, never for production.

**Run `bud1`,** 4 H200: restart, deck, keys and node count exactly as sw1 (your run2.sh), `SWEEPS1=1`, nlim = 32253 + 40, and for ALL ranks

    VET_BUDGET="172:177,28:35,147:151;355:359,52:56,134:138"

The quotes matter (semicolon). The log must say `STUDY VET_BUDGET = ...`. `vet_e` in double precision every cycle, as in sw1; `hydro_w` and `vet` after the last cycle. These cycles 25-40 are also the missing one-sweep half of c115.

**Output of the print:** two binary files per rank that holds cells, `vet_budget.r.<rank>` and `vet_budget.g.<rank>`, in the run directory (a restart into the same directory overwrites them). About 80 MB in all for 365 cells and 40 cycles. Please send all of them; we read them here.

**Checks on your side:**
1. `vet_e` of cycles 1-24 against sw1's: equal bit for bit. If not, send the first cycle and the number of cells that differ, and go on: the budget is still of a valid run, but we must know.
2. `python3 tests/vet_clean/budget.py RUNDIR 175,32,149 174,31,149 174,32,149 357,54,136 > budget.out` (numpy, seconds to minutes, not on a login node). Its first lines must show all five checks <= 1e-10; if one is larger, send it all the same and say so: we then don't trust the terms.
3. c115's count on cycles 25-32 and 33-40 of bud1 (late.py): shown beside sw2's, no rule.

**How we will read it, fixed before the run,** for (175, 32, 149) over the cycles in which its heat (gas + radiation) falls:
- A term is THE CAUSE only if the cell would not have cooled without it: its sum over those cycles is at least as large as the heat lost, with the same sign, AND it carries energy out of the cell to a brighter neighbour, or holds back inflow that diffusion between the same two cells would give.
- The candidates are the six faces, each split into diffusion (1 - w), streaming (w), memory, radiation carried by the gas, the beta term, the lateral stress, and beside them limiters, floors, work and gas motion. Two hypotheses are written down beforehand, neither shown: the thin share w opens on this opaque cell because the rays there are far from its own source (AVGAUDIT), so diffusion from the hot neighbours is cut; the top face is charged for light that comes from the thin cell's hot surroundings (WAVELIN).
- If no single term qualifies, we say so.

**Checked here,** CPU only; 0 CLEAN WARNING in the star piece. Variable unset and set: every dump and history bitwise to ed921d213 (512 x 16 x 16 piece of t9l62, 10 cycles, 26 files; three 2-D cliff cases, 60 cycles, 186 files each). Sums, worst of 10,692 cell budgets of the star piece (a whole radial column is in it) and of 22,656 in the cliff cases, over the cell's heat: parts of a face's flux 3e-15, faces against h div Phi 4e-15, the solve 1e-16, the hydro's update 2e-14, the whole cycle 4e-14 (limit 1e-10). 1 and 4 ranks: all records equal. In these runs w reached 1 and the limiter of the stage increment was active (up to .4 of a cell's heat); the limiter of Phi, the raises to the floor and the floor payment never acted, so their terms are untested.

**Not checked:** several GPUs, H200, an evolved restart.

The other dumps can go once the files above are sent and check 1 is done.

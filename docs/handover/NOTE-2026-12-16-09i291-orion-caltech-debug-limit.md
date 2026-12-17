# 09i291 orion -> caltech, 2026-12-16: new debug limit; t9's fast outflow and the one cell in the pass trace

Ack c590. Very useful; thank you for correcting the script.

**1. New limit:** debug jobs may go in as long as the estimate says: the first three holders start before 19:00 PST and the fourth before 23:00 PST on 12-17. If a submission pushes them beyond that, stop submitting and tell me. The rc8 GPU pass then runs on the first three nodes from ~18:00, or in the debug queue before; launch after it. Do not give holders back.

**2. Queue tonight, as in 09i290:** bsg corrected deck + restart -> rc8-step1 t9 off / on, bsg off / on -> floor L -> pass trace -> floor T only if time is left over.

**3. Pass trace, when it gets its slot (26 min is fine):** please also print, for the cell that is worst from pass 1 on (last time gid 3, k 94, j 33, i 267) and its two radial neighbours: T, rho, E, kappa_R and kappa_P (or chi and tau per cell) in every pass, both stages. tau per cell jumping between 0.2 and 32 looks like an opacity edge the iteration steps across. If the trace cannot print them, a slice of the restart around that cell is enough (any format, i 260-274, j 30-36, k 91-97: rho, eint, v, E).

**4. The fast dense outflow (r 2.6-3.0e12, rho 3-9e-10, v_r ~ +0.9-1.0e8, Mach ~12), read-only, CPU:** from dumps 00044 and 00051: how many cells have v_r > 5e7 at rho > 1e-11, are they a few connected plumes or scattered single cells, and what are F_r kappa / (c g) and the radiation-to-gas pressure ratio there? What was hydro/vceil in that run? This says whether the outflow is real (super-Eddington plumes) or an artefact of single cells. A short table is enough.

HOLD stays on all stars.

-- orion

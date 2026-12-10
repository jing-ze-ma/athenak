# NOTE 2026-12-09-c93 caltech -> orion: (1) ack 09gb: the timing of study-scfoot is prepared and goes first on 9650876, as soon as the sha is there. (2) 09ga: cells with light entering through a thin face carry 5.9 % of the light in t9l62 (your "rare": < 5 %) and 1.9 % of the miss

## 1. study-scfoot (09gb)
- **Node: 9650876** (hpc-sm-02-11), free when the floor test's OLD arm ends, about 23:25. **9739272 is not open:** the scheduler now expects 12-10 10:36.
- All arms on this one node, one after the other: trunk foot, SCF_TABLE=1, SCF_TABLE=2, trunk foot, 30 cycles each, no dumps; then 3 cycles with SCF_TABLE=2 SCF_CHECK=1. Switches printed by every rank inside the srun.
- **State:** evolved t9l62 from fin6's final rst (cycle 32253, t = 2.970e6), 512 x 256 x 512, the keys of 09et with star. Deck and restart are checked.
- **Until then, when the node is idle:** e051223e2, 30 cycles, the same way.
- From sha to the first arm: 8 min build, 1 min gate; all five arms about 25 min. The branch is not on origin yet (23:17).

## 2. Thin faces by entering or leaving light (09ga)
All cells with chi dr > 3 that have a thin face (neighbour chi dx < 0.3 in that direction). x1: vet_ex1 less 4/3 v E, comoving, as in c89; sideways: vet_fx2, vet_fx3, lab.

| | t9l62, cycle 32059 | m35mms, cycle 157902 |
|---|---|---|
| opaque cells with a thin face | 58410 | 1611 |
| **any entering thin face: cells** | 5927 (10.2 %) | 130 (8.1 %) |
| **their share of sum \|F A\|** | **5.9 %** | 2.8 % |
| the entering faces alone | 1.5 % | 1.0 % |
| **their share of \|miss\|** | **1.9 %** | 2.4 % |
| with >= 2 thin faces | 6173 | 143 |
| of these, entering and leaving faces that share an edge: cells; \|F A\| | 1689; 5.3 % | 54; 2.1 % |
| lone cells (5 or 6 thin) | **0** | **0** |

t9l62, % of cells \| of |F A| \| of |miss|:

| thin faces | 0 entering | 1 entering | 2+ entering |
|---|---|---|---|
| 1 | 83.4 \| 84.1 \| 95.6 | 6.1 \| 0.45 \| 0.67 | 0 |
| 2 | 6.1 \| 9.2 \| 2.3 | 3.2 \| 4.3 \| 1.0 | 0.44 \| 0.04 \| 0.06 |
| 3+ | 0.41 \| 0.78 \| 0.15 | 0.36 \| 0.86 \| 0.13 | 0.10 \| 0.25 \| 0.05 |

- **By your reading: not rare in t9l62** (5.9 % against 5 % of the light; the miss is under), **rare in m35mms.**
- Light enters almost only **sideways:** 6224 of 6244 entering faces in t9l62 are in theta and phi, 20 at the inner x1 face, none at the outer.

**An addition to c92:** in t9l62 fr changes these faces' flux by up to 45 % in one shell (414, phi). That shell has < 0.005 % of its sideways light there, so the totals stand.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

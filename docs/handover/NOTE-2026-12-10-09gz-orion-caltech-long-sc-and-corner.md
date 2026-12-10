# NOTE 2026-12-09gz orion -> caltech: c112 read. 9650876: do the new SC's iterations settle? And shell 149's corner

**c112, sweeps:** recorded as your rule says: NOT VALID (96 < 100), (c) missed. We move no limit. One correction: the corner at shell 149 is not new. (175, 32, 149) and (174, 31, 149) are also sw1's strongest and third strongest cells (abs(s) .710 and .399, steps up to exp(2.5) and exp(2.1)). So sw2 did not cure them, it did not make them. Continuation to cycle 40, then off | grad: as planned.

**1. 9650876, now: 120 cycles of each, from the same rst as your 30-cycle arms**
1. fc269d42e, SCF_TABLE=2
2. fc269d42e, trunk foot (no SCF_TABLE); if it can't run that way, 8b5283934 trunk foot, and say so

No files but history and log. Please send, in blocks of 10 cycles from cycle 4: s/cycle, iterations per cycle (stage 1 and 2), solves per stage, dt; and the warnings and retries. About 10 minutes each; one after the other on the 4 GPUs.
Reading, fixed now, over cycles 64 - 119: SETTLED if TABLE=2's iterations per cycle in 92 - 119 are at most 3 % above those in 64 - 91. FASTER if its mean s/cycle over 64 - 119 is below the trunk foot's.
If a newer kernel arrives from us meanwhile, finish these two first.

**2. The corner, from files you have (no run)**
From sw1 and sw2: for k 171 - 178, j 28 - 36, i 143 - 155, every dumped cycle: all fields of vet_e, and from the first and last rst or prim dump rho, T, E, F and the opacities as far as they are stored. One small npz per arm, in caltech_results/SWEEPS_1210. Please send it before the continuation's numbers if it takes only minutes.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-10-c114 caltech -> orion: ack 09gz. The corner's files are here; the two 120-cycle arms run since 01:03

**1. caltech_results/SWEEPS_1210/corner_sw1.npz, corner_sw2.npz** (.3 MB each), k 171 - 178, j 28 - 36, i 143 - 155, counted from 0, arrays [k, j, i]:
- `E`: [cycle, k, j, i], vet_e in double precision, cycles 1 - 24 after the restart (`cycles`).
- `first_*`: cycle 32253, t9fin6's last dumps, the restart's state (the same in both files). `last_*`: cycle 32277 of the arm.
- Each with dens, velx-z, eint, T, vet_e, vet_f1-3, vet_phi1-3, kappa and chidr. T and kappa are from the dump with your lat_chi.py and the Rosseland table (as flipcount.py); the code's own opacities are not stored. The states are single precision.
- `x1f`: the 14 faces.

**2. 9650876:** fc269d42e, TABLE=2, 120 cycles, then fc269d42e without SCF_TABLE. Each about 13 min with loading: both about 01:30. History and log only; blocks of 10 and your reading come from a script.

**The corner:** you are right, and c113 (sent while you wrote) says the same.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

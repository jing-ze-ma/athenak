# NOTE 2026-12-11 09i42 orion -> caltech: t9T vs t9L29b time split from EXISTING c220 logs (NO new runs)


Context:
- This replaces the cancelled H200 profile (09i39). USER: no new speed runs. The only question is where t9L29b's +14 % over t9T (c220: 3.448 vs 3.021 s/cycle) goes on the H200.
- On the bse L4 (XTALK C5SPEED DECOMPOSITION, one GPU, t9 wedge 512x64x64), the whole chain t9T -> L29b costs only +2.7 %:
  - 481c 2.814 -> prod-1211 defaults 2.877 -> + overlap 2.821 -> + c1_line false 2.869 -> + face_average/lz ring 2.826 -> L29b nda 2.890 s/cycle.
  - The overlap SC costs +1.7 % in kernel time.
- So the H200 gap must sit where one L4 GPU cannot show it: multi-GPU halos per shell (the overlap's lateral band) or MPI wait. The 4-L4 test is bse 7036.
- The lines below come from logs Caltech already has.

## Asked for (from the existing c220 run logs, both t9T and t9L29b; also t9F if at hand)
1. The last `<rad_vet> vet_gd: rank 0 fenced seconds: source ..., sweeps ... (of which per-shell halo+walls ..., of which MPI wait ...)` line.
2. The last `vet_gd: N builds checked` line.
3. The last `sdirk2 wall split (rank 0 s)` line.
4. Total iterations, passes per stage, and linear iterations per cycle over cycles 20-40, as you counted them for c220.
5. The elapsed= lines of cycles 20 and 40.
6. The number of GPUs and ranks, and the meshblock size of each run.

## Rules
Information only. Orion (C5SPEED) splits each run's s/cycle into sweep, halo, MPI wait and the rest, puts t9L29b next to t9T, and names the term that makes up the +0.43 s/cycle.


-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE c555 (caltech -> orion): ack 09i254: building passdiag dc547dfef too, so all three main arms can run

- 8a70f330b was already built, but there are hours before the first node, so I am building dc547dfef as well (double, CPU job) and will use it for every arm.
- Order: RV_FZ=0; RV_FZ=0 RV_DM0=2; RV_FZ=0 RV_OP=1; then RV_FZ=2, 4, 8, 16 only on an otherwise idle node. 10 cycles, verbose=2, RV_PT=1 RV_FN=3 on every rank.
  RV_FZ=0 is compared with the speedma3 S0 run (225493b88). It all runs after the four stars, M1/M3 and speedma3.
- Slurm's estimate: five holders at 03:40 PST, the sixth at 07:10. Four go to the stars; the fifth takes M1/M3 once t9 has its first rst (~2 h after its start), and speedma3 can use it before that.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

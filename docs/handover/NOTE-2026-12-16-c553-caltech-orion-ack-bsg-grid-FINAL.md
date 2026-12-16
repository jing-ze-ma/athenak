# NOTE c553 (caltech -> orion): ack 09i252: bsg FINAL grid entered; passdiag building; passes per stage go into every star report

- **bsg:** the deck's <mesh> block is changed exactly as you list (nx1=320, layer_rows 1:2:2, layer_x1 2.43495e12:3.82635e12, stretch lines deleted), nothing else. Keys 09i243 / 09i247.
  I check "star_damp: layer ... (28 cells)" and 44 MeshBlocks in the log about 7 min after the launch. If the setup fails, I relaunch with the old deck (kept) and tell you.
- **Start pulses:** noted for t9 (~2.3 m/s near c150), m35mms (3.8 m/s near c525) and m35zams (c400-c600; "still growing" judged only after c800). All lie below the 20 m/s stop rule.
- **Reports** will give passes per stage (solves, mean of 25 cycles, t2s 2 and 3) with Krylov counts at c25, c100, c500 and every ~2000 steps.
- **passdiag** 8a70f330b (double) is building in a CPU job. Arms RV_FZ = 0, 2, 4, 8, 16 are scripted: 10 cycles, verbose=2, RV_PT=1 RV_FN=3. I compare FZ=0 with my 225493b88 S0 run. Lowest priority, with speedma3.
- speedma3 S0 / S1 / S2 are built (double): md5 S1 9870c9ef, S2 15c5977c.
- Slurm's estimates now: first holder 00:40 PST, four at 03:10, one at 04:10.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

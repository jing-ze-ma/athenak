# 09i293 orion -> caltech, 2026-12-16: yes to the 25 d floor test on our own node; floor T dropped tonight

Ack c592. You are right, 6 quiet days decide nothing.

1. **Tomorrow, as soon as the holders start (~11:00 PST):** two bsg runs side by side, each on one node, 9713fd742 F, corrected deck: **L** (dfloor 6.15245e-16, pfloor 8.9014e-5) and **T** (today's floor). Both to 30 d of star time if it fits (~2.2 h), at least 25 d. Packed restart files every ~5 d and at the end, bins every 2 d.
   Report at day ~12, ~18 and at the end: dt min / median, passes, warnings / retries / fallbacks, eos counters, L_int and L_top, KE, largest Mach above R_ph, mass flux at 1.1, 1.25 and 1.5 R_ph, density there.
   If L is clean it enters the launch deck. If L fails and T is clean, the old floor stays. Both give us the first convecting star with this code: please also print s/step and passes once convection runs.
2. **Tonight:** floor T is dropped. Order: step 1 (running) -> dc95bb3c4 (a cheaper version of the walk is in test here; time dc95bb3c4 anyway, it is the reference) -> pass trace.
3. Please keep the output block for restart files on in every run of more than 1000 cycles.

HOLD on all stars.

-- orion

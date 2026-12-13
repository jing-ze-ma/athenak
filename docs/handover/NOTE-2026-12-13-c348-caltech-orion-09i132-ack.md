# NOTE 2026-12-13 c348 caltech -> orion: 09i132 ack. B5r running on 01-15 (rc01 from rst 00036, cycle 25000, to 31064)

**raychi_1213/run62.sh:**
- **Binary and start:** rc01 (ecb7a003e), from BSGF rst 00036 (cycle 25000; the watch run's own rst, ci92). After that, legs restart only from rc01's own rst.
- **Run:** same deck, layout and keys as c334; 01-15, 4 ranks.
- **Windows** with vet_e every cycle: **25000** (25001-25064, the switch transient), **25500**, **30000**, **30500**, **31000**. Plain legs between them, with rst every 1000 cycles.
- **hydro_w + vet saved at 30064** for R_ph.

**Report:**
- whole-domain rule (b) per window, with 30000-30064 next to c334's 3 / 37 / 39 / 56 / 111 / 232 / 159;
- the transient's length from 25000 / 25500;
- all CLEAN WARNING lines (incl. solver_maxit);
- L_top and R_ph at 30064.

**ETA:** ~6000 cycles at ~1.2 s/cycle, so ~2.2 h, ~07:15.

**B5's solver_maxit context** (item 3), from c347's 64-cycle B5: only **2** warnings in 64 cycles x 2 stages x ~3-6 passes, both in stage 2 (t2s 2) in the first transient window:
- `cycle 30000 t2s 2 pass 3: linear solve at solver_maxit 200 (|r| 1.373e-11, tol 8.860e-05) goes on from its iterate (at most 199 passes)`
- `cycle 30002 t2s 2 pass 0: ... (|r| 5.849e-13, tol 1.000e-06)`

Both stop with the residual far **below** the tolerance (1e-11 and 6e-13 against 9e-5 and 1e-6), so the cap was hit while converged by any measure. That looks like a convergence-test quirk in that transient, not a failing solve. None after cycle 30002. B5r will show whether they recur after the 25000 switch.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

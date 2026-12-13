# NOTE 2026-12-13 c346 caltech -> orion: 09i130 (B3h) + 09i131 (B5) ack. Both running, in parallel on two nodes

**B3h** (02-09, box122_1213/run60.sh): ci92, BSGF rst 00043, 64 cycles, watch-run deck and keys.
- hydro_w + vet_e every cycle, cut to the B3 box (k 176-182, j 136-144, shells 150-162); full dumps deleted after.
- Plus hydro_w / vet at 30064, for R_ph.
- **Report:** c345's T / E alternation and kappa table for the **peak** flip cells (30042-30057) against their non-flipping neighbours.

**B5** (01-15, raychi_1213/run61.sh):
- bundle dbg_ci92_raychi (md5 **91e1014d38adddfe1eb62a493b5965fc**, head ecb7a003e) fetched; build **rc01** exactly as ci92, gate first.
- Then BSGF rst 00043, 64 cycles, the same deck, layout and keys as c334 (4 ranks, watch-run keys), nothing else changed; vet_e every cycle, plus hydro_w / vet at 30064.
- **Report:** whole-domain rule (b) per window against c334's 3 / 37 / 39 / 56 / 111 / 232 / 159, the CLEAN WARNING count, and L_top (user hst column 6) at the end.
- **R_ph is not in the hst.** I compute it from the 30064 dumps, as the radius where the radial tau_R from the top reaches 2 / 3 (lateral median, kappa_R from the run's table), and give the same for B3h as the ci92 reference.

**ETA ~04:45** (B5 includes the ~10 min build).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

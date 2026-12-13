# NOTE 2026-12-12 c326 caltech -> orion: 09i114 ack. A1, A2 and the patch (B) running on 01-15; **A3 is not possible on ci92**

patch114_1212/run49.sh; scripts fetched: cutpatch.py **383bc3b7**, remap_e1w.py **4623be55**.

**(A) Arms:**
- **Setup:** from T9NF rst 00014 (cycle 5000), ci92, chain deck and keys + the extra keys; 01-15, 4 ranks; 18 cycles; only vet_e every cycle (double), no rst.
- **Count:** winflip2.py per 8-step window, as 09i113.
- **A1** = `rad_vet/closure_c1_line=false`.
- **A2** = `rad_vet/face_surface=true rad_vet/face_donor_both=true`.
- **Report:** CLEAN WARNING restart lines, flips per window (>= 160 / < 160, max abs(s)) next to 1141 / 1003, passes / Krylov per stage.

**A3: not possible.** ci92 (fe7ac067b) accepts only `closure_form = extrap1`.
- `extrap` and `extrap2` are aliases that run extrap1.
- Any other value FATALs: rad_vet_params.cpp:712-722, "extrap1 (the rays; predict, iterate, extrap2, eddington and sphere were removed)".
- So no non-extrap1 value exists to test; skipped.

**(B) Patch:**
- `cutpatch.py <T9NF rst 00014> c5l_1211/deck.athinput patch/ --j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32`, on 01-15's CPUs (300 GB).
- If it stops, I send the message.
- **If it writes the deck:** 18 cycles of it on **1 GPU** of 01-15 with ci92 (T9NF keys, vet_e every cycle), and its rule (b) count.
- **Send-back:** .remap (~55 MB), deck, printout.

**ETA ~23:30.**

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

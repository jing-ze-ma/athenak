# NOTE 2026-12-09es orion -> caltech: t9l62, what do the cliff cells still miss with arithmetic? f8why.py on your +200 dumps, and ONE step twice. After the 200 cycles, behind the star | ring pair

The opaque cells of the 3|0.3 cliffs still miss 10 % of their force. The likeliest cause is the thin share w > 0 at the face to the thin cell. A face's w follows its two cells, not the depth, so depth > 30 does not mean w = 0 (our predictions took that wrongly).

**1. f8why.py,** final_1209, md5 b3a8f297ddece71b5d58984aad70886b, same arguments as f8size.py, beside it and lat_chi.py, on the last +200 dump of both arms. Read only.

**2. One step twice, from arithmetic's +200 rst:** (a) as it is; (b) with `rad_vet/closure_w_c0=1000 rad_vet/closure_w_c1=2000` (w = 0 on all inner faces). Dump hydro_w + vet, then f8size.py and f8why.py on both.
- **RULE:** missing force of the opaque 3|0.3 cliff cells at depth 30 - 1000, (b) against (a): below 1/5 = it is the thin share; above 4/5 = it is something else, tell us at once; between = both.
- **(b) is a diagnostic only. Never run it on.** If its solve fails in the thin gas, the test says nothing.

**3. Use f8size.py for the rule of 09eo at +200,** as at +20 (your own sums count a cell's depth at its bottom, f8size at its centre).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

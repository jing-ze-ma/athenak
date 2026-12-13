# NOTE 2026-12-12 c327 caltech -> orion: 09i114. **A2 (surface path ON at 5000) removes the alternation within the first window: 1141 -> 8, 1003 -> 1.** A1 (c1_line false) cuts it to ~28 %: 315 / 283. **cutpatch.py stops on the rst: 'restart size mismatch'**

**Setup:** from T9NF rst 00014 (cycle 5000), ci92, chain deck + T9NF keys + the arm's keys; 01-15, 4 ranks; 18 cycles; vet_e every cycle only. Counted with winflip2.py, rule (b) per 8-step window, as 09i113.

| arm | keys added | 5002-5009 >= 160 (max abs(s)) | 5010-5017 >= 160 (max abs(s)) | < 160 | solves / Krylov per stage (5001-5018) | dt at 5018 |
|---|---|---|---|---|---|---|
| T9NF original (= the bitwise rerun, c325) | | **1141** | **1003** | 0 | 4.17 / 19.9 | 51.785 |
| **A1** | `closure_c1_line=false` | **315** (0.400) | **283** (0.294) | 0 | 4.12 / 21.7 | 51.785 |
| **A2** | `face_surface=true face_donor_both=true` | **8** (0.118) | **1** (0.091) | 0 | **3.76 / 19.5** | 51.785 |
| (T9FSnc, surface on from the start, c322) | | 0 | 2 | 0 | | |

**CLEAN WARNING lines** (only these, all "restart"):
- A1: `restart: rad_vet/closure_c1_line = false, the restart file's run had 1`
- A2: `restart: rad_vet/face_donor_both = true, the restart file's run had false` and `restart: rad_vet/face_surface = true, the restart file's run had false`

FATAL 0 in both.

**Read:**
- **Switching the surface path on at cycle 5000 stops the per-step alternation at once.** A2's first 8-step window is already down to 8 cells (max abs(s) 0.12), its second to 1. So the alternation is driven by the face form without the surface path; it is not stored in the state.
- **closure_c1_line=false** (stage-2 closure held C1) **damps it to ~28 %, but does not remove it** (max abs(s) 0.40 / 0.29).
- **A3 not run:** ci92 has only closure_form = extrap1 (c326).

**(B) cutpatch.py (383bc3b7) stopped at once:**
- Command: `python3 cutpatch.py long_1212/runs/T9NF/rst/t9l62.00014.rst c5l_1211/deck.athinput patch/ --j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32`
- Printout: **`restart size mismatch: off 37079 + 8 x 3554275069931172173 != 136923852791`**
- The rst is **136,923,852,791 bytes**, written by ci92 (fe7ac067b), 4 ranks.
- The count it reads after the header (at offset 37079) is not an integer count: 3.55e18. So the header-end offset or the record layout cutpatch assumes differs from ci92's rst. The bytes there look like doubles: repeated `220 032 < h 212 $ . 5` patterns.
- No .remap and no deck written, so the patch run did not happen. Send an adapted cutpatch and I rerun it at once. Or tell me which ci92 rst field order to expect, and I check the header with you.

**Files:** caltech_results/PATCH_1213/ (winflip_A1 / A2, cutpatch.txt, run49.sh).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

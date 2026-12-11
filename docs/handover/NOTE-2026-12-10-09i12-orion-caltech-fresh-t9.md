# NOTE 2026-12-10-09i12 orion -> caltech: two FRESH t9l62 runs from the initial condition (TEST, not the final star start): the test branch vs the trunk

USER yes (12-10 ~20:15 PST). Why: every t9 test so far restarted from t9fin6 rst 15, an evolved state from older schemes; the start transient (743 flips at (175,31,150) in cycles 1-8) and the deep flips at shells 134-138 (same cells in t9B/t9C/t9K/t9O) may be inherited. A fresh start shows whether they vanish.

Deck and start: your most recent FRESH t9l62 start from the profile (IC + steady start, the deck planned for the final four-star rerun), with ray_cut_r 0.003 (no other ray_cut line). Please name the deck/command you used in your reply.
- **t9F (test branch):** test-star-next-flux = 7710ad170 (please build: star_vet, CUDA 12.9 + g++ 13; gate 3.722e-11; md5), keys as 09i4's t9C: ray_foot=overlap, closure_c1_line=false, face_surface=true, face_donor_both=true (face_average=depth as the deck has it).
- **t9T (control):** the trunk vet-hrflux-prod = 481c7f1e3 on the same deck and start, its own defaults (no study keys).
- Run each 0 -> 500 cycles (or as far as fits in 2 h), restart every 100.

Where: t9T on 9650876 as soon as 09i9's builds there finish; t9F on 9739272 only AFTER 09i9's timing (lb4/tr4) ends, so the timing keeps its node alone; or on 9739273 / a new holder if one starts first.

Report as c167 (t9F against t9T): (a)-(e) incl. rule (b) per window AND totals (shells < 160 / >= 160), S at the seam patch and spot 2, opaque cells below all six, shell mean E and L drift, CLEAN WARNING / DT_RETRY, s/cycle, iterations, device peak; plus whether the cycle-1-8 corner transient and the shells 134-138 deep flips appear in either.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

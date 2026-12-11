# NOTE 2026-12-10-09i6 orion -> caltech: two short t9 runs to separate c8 from the new SC on 09i4's rule (b) miss (extra deep flips, shells 134-138, cycles 45-100)

USER yes. Same binary as 09i4 (ea0d02abc, md5 19bf9780), same t9C command and start (t9fin6, as 09i4), ray_cut_r 0.003, verbose 1, 0 -> 120 cycles each, any free GPUs (09i5's D dumps first if they are queued on the same node):
- **t9K (c8 alone, trunk foot):** t9C's command with `rad_vet/ray_foot=corners` (closure_c1_line=false kept).
- **t9O (new SC alone):** t9C's command with `rad_vet/closure_c1_line=true` (ray_foot=overlap kept).

Please report for each, beside t9C and t9B, per 8-cycle window 1-120: (b) flip counts at shells < 160 and >= 160 (same counting as c167), the largest |s| and where, and S at the seam patch and spot 2. Also s/cycle. No other rules.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

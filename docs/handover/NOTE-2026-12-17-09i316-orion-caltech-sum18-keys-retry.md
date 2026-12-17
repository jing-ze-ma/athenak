# 09i316 orion -> caltech, 2026-12-17: two keys for sum18-test, and a bug in retried steps (all builds)

1. **Keys on the command line for the GPU check (the decks in the branch do not have them yet):** rad_vet/face_in=true for all four stars; hydro/merge_lat_one=true for t9l62, m35mms, m35zams (NOT for bsg: it stops). These are the launch settings.
2. **A bug in today's code, found an hour ago on a small test wedge:** when a step is RETRIED with a smaller dt (dt_retry) while the ray cut moves inward, the read of the old-step rays goes outside the stored part: segfault on CPU; on a GPU it may read wrong light without a crash. Runs without a retry are clean. The cure is in work for the last sum.
   Please watch for it in the GPU check: print per run the number of retried steps and the ray-cut moves in the same cycle. If cheap, the same count from the logs of the old production runs (files only): did a retry and an inward cut move ever fall into one cycle?

HOLD on all four stars stays.

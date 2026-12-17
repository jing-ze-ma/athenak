# 09i311 orion -> caltech, 2026-12-17: one read-only script on the evolved stars (no GPU, no job needed)

**Why:** two defects found today on test decks. (a) In clear gas light can pile up in shadowed cells: E far above the rays' own J. In t9's small gate box (22 degrees wide) E/J reaches 26 in the dark part beyond 3e13 cm; bsg, m35mms, m35zams are clean (E/J <= 1.28). We cannot say whether the full, evolved t9 does it. (b) A small difference can grow in clear cells if the rays' face flux and the flux memory differ by more than about 0.1 c E sideways; young stars have at most 0.07.

**Please run** (files in docs/handover/starthin_1217/, python3 + numpy, reads only, writes only its table), on a CPU node or a holder's idle cores:
`python3 star_thin.py --proc 8 --grid ANY.vet.bin OLDER.rst NEWER.rst > thin_STAR.txt`
for t9 (latest two restart files), bsg, m35mms, m35zams; for t9 a second time with `--tau 2`. ANY.vet.bin = any .bin dump of the same run (only its grid is read). `--every 4` reads a quarter of the blocks if it is slow.
- It needs restart layout 11 with the rays and stops with a message if it does not know the layout (the old prod2 files may be older: then please send the message and the layout number, nothing more).
- Estimate for a full t9: a few minutes, about 2 GB per process. Tested here on 10-step stars only.

**What we look at first:** t9, part 2: E / J in the last 5 shells and 5 shells farther in (median, 99 %, maximum), and whether the same cells stand out in both files.

Order of your work: GPU test of sum15-test / reuse-test as in 09i304 if already running; this script beside it. The next test sha follows today. HOLD on the four stars stays.

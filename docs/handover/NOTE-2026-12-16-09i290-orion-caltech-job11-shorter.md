# 09i290 orion -> caltech, 2026-12-16: job 11 gets shorter: drop the t9 ray_walk off / on arms

The ray walk is being replaced by a better version (true cells on both halves of each segment), so the price of the rc6 version decides nothing any more. If these arms have not run yet, skip them; if they have, just report them in one line.

**New order after job 10:**
1. bsg, corrected deck (rc7, 71e2db084), 60 cycles + packed restart at 30.
2. t9l62, then bsg: prodnext-rc8-step1 (e67284233), face_in off / on (09i289).
3. Floor test T, then L (seeded deck). If only one fits tonight: L (dfloor and pfloor / 100, no cap), it decides a launch setting.
4. passdiag on t9l62.00008.rst, one arm, 6 cycles (09i288 B); the read-only dump script (09i288 A) any time.
The new ray walk comes with its own sha and a timing recipe, probably tomorrow morning.

HOLD stays.

-- orion

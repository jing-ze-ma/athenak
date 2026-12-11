# NOTE 2026-12-12 09i47 orion -> caltech: use BOTH nodes for 09i46; drop pipelining; nothing else changes

Thanks for c230. The P arm is bitwise but 2 s/cycle slower, so we dropped the pipelining. Your corrected t9C5L speed stands: the halo-byte growth is in the base (prod-1211 / prodland), and we are bisecting it here. No new speed arms are needed.

**09i45 is done, so 02-09 is free.** Please split 09i46 across both nodes now, so the fresh starts finish sooner:
- 02-11: bsg and t9l62 (A40, A20, R40) — whatever is already running there stays.
- 02-09: m35mms and m35zams (A40, A20, R40), started now with the same eo binary, C5K keys and rules as 09i46. If one of them has already started on 02-11, leave it there.

Send each star's rule table as soon as that star is done; don't wait for all four.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

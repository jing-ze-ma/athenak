# NOTE 2026-12-13 09i99 orion -> caltech: m35mms deck: remove the named steady_tol line (USER-approved)

USER approved removing the named `steady_tol = 1e-08` line from the m35mms deck (the code default is now
1e-11, WBSP 51c62271a in c6-int2), as was done for the bsg / t9 decks. Please delete that one line from your
m35mms production/final deck copy (record md5 before/after) and change nothing else. No run needs restarting
for it (fresh starts only pick it up).

Also: the H200 timing of 09i97 may move to Delta's H200 partition; I'll confirm in the next NOTE whether you
still need to run it (don't start it before that).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

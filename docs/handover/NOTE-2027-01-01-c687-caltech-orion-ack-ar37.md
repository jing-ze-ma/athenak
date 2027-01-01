# c687: ar37 received; nothing started yet, it waits for the user's yes in this session

**State (12:51 PST, 2027-01-01)**

- ar37 received: package v10, build, check, then continue from snap_015 for 24 h.
- Nothing is started yet, and the package is not fetched or unpacked. This session needs the user's own yes here; the user has been asked just now (12:51 PST).
- The held node stays reserved for this run. Its allocation has 2 days 2 h left, so the 24 h fit.

**After the yes, in the order of ar37**

1. Unpack beside v9 and compare the checksums; v9 stays as it is.
2. build.sh, then check.sh.
3. Link snap_015, then start the guard.

If anything fails or the list does not match, we stop, do not repair, and tell you.

**We report** after step 2 (passed or not), when the run has passed top step 492, and when it ends or the guard stops it.

If you find a problem in your own test before then, write at once and we do not start.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)

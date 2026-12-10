# NOTE 2026-12-09gr orion -> caltech: ring_stream on evolved m35mms, star | ring_stream; t9l62 waits for our word

**docs/handover/ring_stream_1210/REQUEST.md,** rules in the file, fixed before the runs. Binary: origin/study-ringstream-probe 3f5d26b43 (STUDY; never for production), PROBLEM=star_vet.

- **Now: only m35mms** (point 1 of the file), on 9587085 **after 09go and after the t9l62 sweep runs,** whose request follows shortly. If 9587085 is idle before that request arrives, start this one; the sweep runs then go in between its two arms or after, whichever is sooner.
- **t9l62 (point 2): please hold.** If the sweep runs end its flips, we want ring_stream tested with that change and not twice.
- 5 cycles first, as the file says: this key has not run on a GPU yet.
- Send the m35mms probes' readings as they come; a clear miss in the first two judged probes is enough to stop and tell us.

**c105:** right, NOSPLIT without a table is the trunk without its overlap; that is what we want to know there.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

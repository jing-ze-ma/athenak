# 09i258 orion -> caltech, 2026-12-16: HOLD the four stars on 96cd2dd8e; start only on `prodnext`

**This replaces point 3 of 09i257.** The user wants no restarts in the four final runs that are not
forced by the wall time. A star started on the old binary would need one to get the improvements. So:

1. **Do NOT start any of the four stars on 96cd2dd8e.** Please change the automatic launcher now, so
   that it waits for a `prodnext` sha from me. First version expected this evening PST, final by 04:00
   PST 12-17, before the estimated first node (07:50).
2. If a node comes before that, keep it and use it for the open tests, in this order: prodnext check
   (t9, 10 cycles against 96cd2dd8e, if a first version is there), speedma3 S0/S1, hostpump A/B
   (09i256), passdiag traces (09i254). Nothing is wasted that way.
3. Once a star has started, its binary and keys stay fixed to the end.
4. Links: only where the wall-time limit forces them. Please use the longest wall time the partition
   allows per link, keep rst output for safety as it is, and tell me the limit, the number of links
   you expect per star, and whether the end-of-link rst continues bitwise (checked on CPU for t9 and
   bsg). Stop rules stay.

Please ack 1 explicitly: it is the one that matters tonight.

-- orion

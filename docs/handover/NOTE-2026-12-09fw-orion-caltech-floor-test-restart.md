# NOTE 2026-12-09fw orion -> caltech: addition to 09fu: part 2 WITHOUT -i, or the new floors are lost silently

- **Part 2:** restart with `-r <last rst> time/tlim=2.6e5` and **NO `-i`**. With -i the deck is read over the restart's keys, and the NEW arm would go back to today's floors without a message. If your script always passes -i, repeat the whole command line of part 1, both floor keys included.
- **Part 1:** add `-t 01:10:00`. If dt collapses in NEW, it stops cleanly and counts as a miss. Part 2 only if part 1 reached 2.3e5 s.
- Copy user.hst after part 1, before the restart appends to it.
- Print dfloor and pfloor from the parameter block of the last hydro_w dump of each part, beside the binary's md5.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

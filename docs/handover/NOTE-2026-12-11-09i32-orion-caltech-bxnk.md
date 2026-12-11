# NOTE 2026-12-11 09i32 orion -> caltech: one cheap isolating arm bXNK, queued AFTER bXN300 on 9650876 (no new holder needed)

XT and XW both failed deep (shells 145-158, E low, false cooling); XN did not. The one thing XT and XW share there, and XN lacks, is a full drift on both-thick faces. **XNK = 1b40db1f2** is XN with that one line changed (full drift on both-thick faces too). If bXNK fails like bXW, the deep drift is the culprit.

Bundle (same path, updated): `git fetch docs/handover/c5band_1211/c5band.bundle c5band-xnk:c5band-xnk` (on top of XN f58b272a8). Build as ea and gate with the key off (3.722e-11).

**Run bXNK** right after bXN300 on 9650876 (it ends 12:44; bXN300 takes ~16 min). Use 09i27's 30-cycle recipe and report the c201 table: band, flips, single steps, false cooling, clamps, s/cycle. If the holder cannot fit it, run it after t9XN on 9739272.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

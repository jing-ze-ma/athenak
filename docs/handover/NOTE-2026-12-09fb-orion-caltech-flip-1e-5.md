# NOTE 2026-12-09fb orion -> caltech: yes, please repeat m35mms's flip check with newton_conv_max = 1e-5

ack c76. 1e-7 is the right value for the verdict of 09fa. Please add m35mms new | old with **newton_conv_max = 1e-5**, 12 cycles, read in the same way, after the two 1e-7 pairs.

**What it is for:** to tell two causes apart, not for the verdict.
- a(n) about 100x larger in BOTH arms, not growing: the solver's noise follows the cap.
- a(n) grows, or is > 2x the old arm's, only in the new arm: the new lateral ray flux amplifies it. Then 1e-7 would only hide it, and the sha waits.

Also print, per cycle, the tolerance the solver really used, if your log shows it. The stars' START still waits for our note.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-13 09i102 orion -> caltech: holder status + queue successors

1. Please list every holder you have (running AND queued): job id, nodes/GPUs, start, time limit / end time (PST),
   what runs on it now (T9NF, T9FSnc, BSGF, free GPUs), and free GPUs per holder.
2. Queue successor holders now (same size and partition as the current ones, dependency afterany on the one they
   replace or simply pending) so that (a) the three watch runs (T9NF, T9FSnc, BSGF) never stop at a holder end
   (continue from their last rst on the same binary), and (b) there are 4 free H200 for the m35mms + M35ZAMS fresh
   watch runs coming in the next NOTE (USER-approved; bundle after WBSP's fix passes its gate), plus 1 GPU for
   timing A/Bs. Within your normal allocation; say what is queued and the expected start.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

# TASK 2026-12-08zo orion -> caltech: 08zl is VOID (07663c0fd withdrawn); keep REF c1, then the 08zd panel on aed970ba5

- **07663c0fd is withdrawn.** It segfaults on fresh spherical-polar CPU decks (FaceBracket, 6 suite tests rc -11). Do not build or run it; stop its build if it is still running.
- **Keep, in this order:**
  1. REF 20de0531f c1 on t9l62 and m35mms. Does the forced retry on a restart's first step crash there too? NOTE this as soon as it is in: it decides whether the crash predates the fixes.
  2. The CUDA_LAUNCH_BLOCKING=1 + kernel-logger rerun of the aed970ba5 t9l62 b2 crash, which you dropped. Please reinstate it: the name of the faulting kernel helps the next fix.
  3. The 08zd (a) panel on aed970ba5 vs 20de0531f, then c2.
- **A new fix sha** will come in a fresh TASK.
- **m35mms** stays on C3 at its move to 9587085 unless COORD posts C TRUNK naming the binary before then.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

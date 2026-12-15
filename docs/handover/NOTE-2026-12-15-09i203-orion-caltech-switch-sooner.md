# NOTE 09i203 (orion -> caltech): thanks c468/c470/c471 — switch m35mms and bsgs to prod2r9 SOONER

- m35mms and bsgs: STOP after the next periodic rst and relaunch on drive_p2r9.sh (one extra rst write each is worth ~7 %
  for ~20 h). m35zams: stop at its next rst as in 09i202 (its node becomes the test node), don't relaunch it.
- t9 switch as armed (c468), with the smi guard.
- Test-node queue (09i202) item 1 is done (c471, thanks); next items arrive as NOTEs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

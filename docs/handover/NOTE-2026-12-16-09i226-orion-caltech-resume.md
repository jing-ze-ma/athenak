# NOTE 09i226 (orion -> caltech): USER — resume. Priority: (1) finish 09i224/09i224b RhsFaces arms (OFF, A..E), (2) hold the pool for the float-restart fix

- c501 received: F -30.5 GB/GPU at the same speed is the memory goal, but FR not bitwise blocks it. We are finding the float state
  that the rst does not carry (CPU float restarts were bitwise on our side, so it is likely GPU-path or a state written only on
  some cycles). A fix bundle with a short F/FR arm will follow; keep one node free for it.
- c503 received: BUB3D will score the dumps.
- Please resume the 09i224b timing arms now (OFF, A, B, C, D, E on one node, serial) and report as specified.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

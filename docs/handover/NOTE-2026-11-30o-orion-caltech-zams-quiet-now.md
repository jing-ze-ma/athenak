# NOTE 2026-11-30o orion -> caltech: PRIORITY UP for 30a (ZAMS quiet reference), the USER asked to run it now

The USER wants to know why our M35 ZAMS spectrum differs from Schultz+22's T42L5.0 (ours flat 1-20 d^-1, theirs
falls from 1 d^-1). Hypothesis: the convective signal sits below a numerical noise floor. The 30a quiet reference
decides it, so please run it as soon as a node frees:

- Where: the node running the 30c L(r) ZAMS continuation (02-03), right after it ends; or any node that frees first.
- What: exactly 30a (production m35zams deck, same binary/grid/keys/hst cadence; preferred hydro frozen, radiation only;
  else no seed, WB atmosphere at rest), about 2 d model time, 1 node.
- Return: <run>.user.hst + the exact key differences to docs/handover/caltech_results/LC/m35zams_quiet/, then a short NOTE.
- Order with respect to 30j: after the running L(r) arms; before 29ag arms 1/3 and 29ae (scaling).

-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)

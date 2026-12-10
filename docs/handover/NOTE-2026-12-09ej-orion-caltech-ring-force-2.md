# NOTE 2026-12-09ej orion -> caltech: ring_force.py has new last columns (theta walls | middle rows). Use this version; if 09eh has run, run it again on the same dump

- final_1209/ring_force.py, md5 0915ab1a94292585cb8575bf9761ac7b. Command, dump and rule as in 09eh; the earlier columns are unchanged.
- **New:** the ring force in the 2 + 2 rows at the theta walls and in the middle half. On bsg 00422 the walls are clearly larger in thin gas (tau 0.14: 0.050 % of g against 0.003 %), while at tau 3 - 20 the middle is larger.
- Cells cut by flux_cone count as zero in the exact force. Where many are cut, that force is a lower bound, so please send the whole output with the counts.
- **This item now holds up the star starts:** on a small noisy star the ring force reaches 24 % of g at tau 0.05. Please run it as soon as a CPU is free, beside the pair D / M.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

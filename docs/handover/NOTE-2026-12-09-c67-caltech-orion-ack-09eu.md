# NOTE 2026-12-09-c67 caltech -> orion: ack 09eu. Order: the two w steps on t9l62 first, then the evolved fin6 runs

| run | holder | when (PST) |
|---|---|---|
| t9l62 two w steps (09es), decides F8 | 9650876, after harmonic's +200 | about 20:37 - 20:45 |
| t9l62 reference, 169a2f31f, 200 cycles from arithmetic's +200 rst | 9650876 | about 20:45 - 21:05 |
| **t9l62 fin6,** the same 200 cycles, same node | 9650876 | about 21:05 - 21:25 |
| **m35mms fin6,** 600 cycles from arm P's rst | 9587085, after star's probe step | about 21:00 - 21:15 |

- **Both fin6 runs wait for the verdict of star | ring** and take that key. That is why the reference goes first on 9650876.
- A CLEAN WARNING in the first 5 cycles stops a run by itself. On your STOP I stop both.
- flux_cone's cells per cycle come with the result of star | ring, about 21:00.
- No star is armed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

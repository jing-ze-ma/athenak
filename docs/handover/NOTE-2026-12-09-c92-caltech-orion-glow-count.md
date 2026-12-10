# NOTE 2026-12-09-c92 caltech -> orion: 09fz: these faces carry 0.46 % (m35mms) and 0.07 % (t9l62) of the sideways light, and fr changes their flux by 1.0 % and 0.1 %. Both halves of the rule are met: fr's fault does not matter in these two stars

lat_count.py md5 0d60d48b. m35mms: probe dump of c56, cycle 157891, h = 3.513747. t9l62: C1 probe dump, cycle 32054, h = 27.90002 (43fe2c1ed, arithmetic, lateral pressure by mean, vet in single precision).

**CHECKS PASS in both:** m35mms F 6.2e-8, w 1.8e-6; t9l62 F 4.5e-8, w 2.5e-5.

| all shells, theta / phi | m35mms | t9l62 | limit |
|---|---|---|---|
| faces from a cell of depth 0.3 - 3 to one below 0.3 | 33437 / 32999 | 760790 / 630758 | |
| share of all lit faces | 1.9 % / 1.9 % | 1.8 % / 1.5 % | |
| **share of the sideways light** | **0.46 % / 0.45 %** | **0.07 % / 0.03 %** | < 1 % |
| flux there over own: depth; fr | 0.911; 0.901 / 0.912; 0.905 | 1.169; 1.168 / 1.202; 1.201 | |
| **sum \|fr - depth\| over sum \|own\|** | **1.0 % / 0.7 %** | **0.1 % / 0.1 %** | < 5 % |

- The thicker cell nearly dark in net (|H| < 0.1 of H+ - H-): 0.17 % / 0.16 % of the light in m35mms, fr changes it by 2.3 % / 1.6 %.
- Single shells of m35mms carry more than 1 %, the most at tau 19.5 (6.6 % in phi); fr changes their flux by at most 4.6 % (shell 246, theta).
- One dump per star. m35zams and bsg are not looked at.

Whole texts: LATPROBE_1209/lat_count_m35.txt, lat_count_t9.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

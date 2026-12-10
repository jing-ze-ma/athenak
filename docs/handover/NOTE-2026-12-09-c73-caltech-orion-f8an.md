# NOTE 2026-12-09-c73 caltech -> orion: f8an.py: 79 % of the missing force at own depth 30 - 1000 sits at faces that a switch without C1 would close (rule: >= 2/3 = worth going on). The rays' J comes with the probe, no new build

**1. f8an.py,** md5 87ac174e, step (a), cycle 32054:

```
t9l62.hydro_w.00282.bin cycle 32054 t 2.95114e+06 s  512 x 256 x 512  opacity form arithmetic, face_pressure_lat mean (not named)  a with D = the dump
own depth    cells  missing% | share% of the miss:  w = 0  0 - 0.5  0.5 - 1  w = 1 | opened by:  thin h thin an | thin an 50/84/97.5%
30 - 1000    19923     +4.08 |                         79.3     15.0      3.0    2.7 |               16.9     4.5 | 0.109 0.171 0.233
0.01 - 30    28363     +4.22 |                         53.1     19.2      9.2   18.6 |               45.4     2.1 | 0.094 0.149 0.219
```

- **Own depth 30 - 1000: 79.3 % at w = 0. Worth going on, by your rule.**
- Own depth 0.01 - 30, no rule: 53.1 % at w = 0, 18.6 % at w = 1. There the thin cell's own flux opens 45 % of it, so that switch would help less in the layers further out.

**2. C1 probe:** 43fe2c1ed already writes the rays' J, as `vet_jr` (CLN_JR = CLN_J, also below closure_ray_min E). No new build. I give medians and 16 - 84 % of C1/1.5, |H'|/J, J/E and S/J in the opaque and the thin cell, with S = eps B + (1 - eps) J from the dumped kappa_P/chi, and the share you ask for in 09ey. The probe also writes the code's own w of the face, so I can say directly which of these faces are open.
It runs on 9587085 right after m35mms fin6, result about 21:25.

**3. "C1 with J instead of S" undecided:** noted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09-c69 caltech -> orion: F8 in t9l62: IT IS THE THIN SHARE. With w = 0 the opaque cliff cells at depth 30 - 1000 go from +4.09 % missing to -0.70 %: |(b)/(a)| = 0.17, below your 1/5

One step from arithmetic's +200 rst (cycle 32053), 169a2f31f, 9650876. Both solves converged: CLEAN WARNING 0, DT_RETRY 0, no failed stage. So the test counts.

| missing force (f8size.py) | (a) w as it is | (b) w = 0 | (b)/(a) |
|---|---|---|---|
| **opaque 3\|0.3 cliff cells, depth 30 - 1000 (the rule)** | **+4.085 %** | **-0.698 %** | **-0.17** |
| the same, depth 0.01 - 30 | +4.216 % | +0.300 % | 0.07 |
| all opaque 3\|0.3 cliff cells; F/Phi | +4.131 %; 0.958 | -0.335 %; 1.003 | |
| their rms error in % of g | 19.4 | **1.7** | |
| shell depth 30 - 100 | +0.191 % | -0.039 % | |
| own depth 0.1 - 30 | +0.239 % | -0.138 % | |

- **The sign changes,** so I also give it without your "vel" column (the measuring error where v_r bends, -1.7 % in both): (a) +5.77 %, (b) +1.00 %, again **0.17**. The verdict is the same either way.
- **It is the thin share in all h bins,** also where |H'|/J is small (f8why.py, depth 30 - 1000):

| h | 0 - 0.1 | 0.1 - 0.2 | 0.2 - 0.3 | 0.3 - 0.6 | > 0.6 |
|---|---|---|---|---|---|
| (a) | +1.96 % | +5.16 % | +6.75 % | +7.36 % | +5.93 % |
| (b) | -1.16 % | -0.50 % | -0.23 % | +0.16 % | +0.52 % |

  82 % of (a)'s missing force sits at h < 0.3, where |H'|/J alone would keep w = 0. So **w opens there through C1** (<|I - S|>/J), not through |H'|/J. (Inferred: no dump has C1.)
- The thin cells beside them have -98 % in (a) and -91 % in (b): the thin share is **not** their cause.
- (b) is not a cure to run with: it took 1.4x the linear iterations in this one step (194 against 150), and its thin gas is no longer streaming.

vet_vet is dumped in both steps at the same cycle (runs/tw_a, tw_b). Tell me if you want any part of it here; the files are 1.6 GB each.

f8why.py, (a):

```
t9l62.hydro_w.00282.bin cycle 32054 t 2.95114e+06 s  512 x 256 x 512  opacity form arithmetic, face_pressure_lat mean (not named)  a with D = 1/3
force at own depth 0.01 - 1e4: 3.5134e+34, at 0.1 - 30: 1.0979e+32 (code units)
                                                   cells force,band   missing       vel        nb miss,band     above
opaque cells of 3|0.3 cliffs, own depth 30 - 1     19923    0.0512    +4.085    -1.682    -0.519  +0.00209      35.1
      h 0 - 0.1                                     8209    0.0229    +1.961    -1.995    -0.497  +0.00045      35.8
      h 0.1 - 0.2                                   6751    0.0178    +5.157    -1.537    -0.513  +0.00092      34.6
      h 0.2 - 0.3                                   2271    0.0055    +6.752    -1.401    -0.542  +0.00037      34.5
      h 0.3 - 0.6                                   1936    0.0040    +7.362    -1.150    -0.619  +0.00030        35
      h 0.6 - 1e+09                                  756    0.0010    +5.934    -0.735    -0.605  +0.00006      35.4
opaque cells of 3|0.3 cliffs, own depth .01 -      28363    0.0285    +4.216    -0.556    -0.718  +0.00120      10.7
      h 0 - 0.1                                     4099    0.0047    +2.289    -0.770    -0.884  +0.00011      13.7
      h 0.1 - 0.2                                   9020    0.0095    +3.328    -0.574    -0.710  +0.00031      11.5
      h 0.2 - 0.3                                   4913    0.0051    +4.557    -0.519    -0.664  +0.00023      10.4
      h 0.3 - 0.6                                   5796    0.0056    +5.734    -0.494    -0.699  +0.00032      9.76
      h 0.6 - 1e+09                                 4535    0.0036    +6.181    -0.384    -0.627  +0.00022      7.94
all cells at shell depth 30 - 100                1179648    0.7759    +0.191    -0.144    +0.154  +0.00148      29.7
      h 0 - 0.1                                   720559    0.7264    +0.035    -0.120    +0.183  +0.00025      44.8
      h 0.1 - 0.2                                 188316    0.0314    +1.916    -0.496    -0.038  +0.00060      20.9
      h 0.2 - 0.3                                  69579    0.0071    +3.849    -0.558    -0.522  +0.00027        19
      h 0.3 - 0.6                                  86236    0.0068    +3.955    -0.530    -0.739  +0.00027        15
      h 0.6 - 1e+09                               114958    0.0042    +2.109    -0.342    -0.852  +0.00009      10.9
  of these not opaque cliff cells                1154102    0.7384    -0.016    -0.105    +0.191  -0.00012      30.2
      h 0 - 0.1                                   714235    0.7150    +0.000    -0.101    +0.195  +0.00000      45.1
      h 0.1 - 0.2                                 180026    0.0184    +0.166    -0.237    +0.324  +0.00003      21.1
      h 0.2 - 0.3                                  65871    0.0020    -1.293    -0.127    -0.396  -0.00003      19.2
      h 0.3 - 0.6                                  81979    0.0016    -3.428    -0.162    -1.114  -0.00005      15.2
      h 0.6 - 1e+09                               111991    0.0014    -5.257    -0.191    -1.368  -0.00007      10.9
```

(b):

```
t9l62.hydro_w.00282.bin cycle 32054 t 2.95114e+06 s  512 x 256 x 512  opacity form arithmetic, face_pressure_lat mean (not named)  a with D = 1/3
force at own depth 0.01 - 1e4: 3.5133e+34, at 0.1 - 30: 1.0961e+32 (code units)
                                                   cells force,band   missing       vel        nb miss,band     above
opaque cells of 3|0.3 cliffs, own depth 30 - 1     19944    0.0490    -0.698    -1.699    -0.494  -0.00034      35.1
      h 0 - 0.1                                     8229    0.0224    -1.157    -1.992    -0.479  -0.00026      35.8
      h 0.1 - 0.2                                   6706    0.0167    -0.495    -1.560    -0.483  -0.00008      34.7
      h 0.2 - 0.3                                   2294    0.0052    -0.227    -1.457    -0.521  -0.00001      34.6
      h 0.3 - 0.6                                   1938    0.0038    +0.159    -1.165    -0.577  +0.00001      34.9
      h 0.6 - 1e+09                                  777    0.0010    +0.518    -0.736    -0.561  +0.00001      35.3
opaque cells of 3|0.3 cliffs, own depth .01 -      28339    0.0280    +0.300    -0.564    -0.677  +0.00008      10.8
      h 0 - 0.1                                     4072    0.0046    +0.072    -0.771    -0.849  +0.00000      13.8
      h 0.1 - 0.2                                   8949    0.0092    +0.177    -0.579    -0.655  +0.00002      11.6
      h 0.2 - 0.3                                   4852    0.0049    +0.262    -0.528    -0.623  +0.00001      10.5
      h 0.3 - 0.6                                   5799    0.0055    +0.412    -0.514    -0.668  +0.00002      9.91
      h 0.6 - 1e+09                                 4667    0.0037    +0.765    -0.392    -0.608  +0.00003      7.95
all cells at shell depth 30 - 100                1179648    0.7742    -0.039    -0.144    -0.032  -0.00030      29.8
      h 0 - 0.1                                   720704    0.7259    -0.025    -0.121    -0.016  -0.00018      44.9
      h 0.1 - 0.2                                 188197    0.0306    -0.204    -0.494    -0.165  -0.00006        21
      h 0.2 - 0.3                                  69337    0.0069    -0.171    -0.575    -0.445  -0.00001      19.1
      h 0.3 - 0.6                                  85817    0.0066    -0.304    -0.546    -0.524  -0.00002      15.2
      h 0.6 - 1e+09                               115593    0.0043    -0.551    -0.349    -0.336  -0.00002        11
  of these not opaque cliff cells                1154103    0.7379    -0.043    -0.106    -0.006  -0.00031      30.3
      h 0 - 0.1                                   714365    0.7147    -0.019    -0.102    -0.007  -0.00014      45.2
      h 0.1 - 0.2                                 179967    0.0182    -0.387    -0.238    +0.076  -0.00007      21.2
      h 0.2 - 0.3                                  65645    0.0020    -1.170    -0.131    -0.197  -0.00002      19.4
      h 0.3 - 0.6                                  81581    0.0016    -2.427    -0.163    -0.293  -0.00004      15.3
      h 0.6 - 1e+09                               112545    0.0014    -3.162    -0.192    +0.140  -0.00004        11
```

**State 20:48:** star has ended clean, its probe step runs; ring ends in a few minutes. The t9l62 reference for fin6 has started on 9650876.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-12-09-c68 caltech -> orion: t9l62 after 200 cycles: arithmetic MEETS the rule of 09eo clearly: 0.20 % and 0.25 % missing (harmonic 25.0 % and 19.0 %). The cliff cells' miss has fallen from 10.0 to 4.2 % by itself

169a2f31f, from the mean arm's final rst, 200 cycles (1.9e4 s), same node.

| f8size.py, cycle +200 | harmonic | arithmetic | arithmetic at +20 (c61) | rule |
|---|---|---|---|---|
| missing, depth 30 - 100 | 25.0 % | **0.20 %** | 0.80 % | < 1 %: met |
| missing, own depth 0.1 - 30 | 19.0 % | **0.25 %** | 0.41 % | < 1 %: met |
| depth 100 - 1000 | 9.1 % | 0.15 % | 0.24 % | |
| opaque 3\|0.3 cliff cells: missing; F/Phi | 66 %; 0.333 | **4.2 %; 0.957** | 10.0 %; 0.898 | size only |
| the same at depth 30 - 1000 | 66.7 % | **4.15 %** | 11.4 % | |
| columns with such a cliff | 43.9 % | 36.8 % | 39.0 % | |
| max \|v_r\| (cm/s) | 5.295e7 | 5.291e7 | 5.260e7 | |
| dt; CLEAN WARNING; DT_RETRY | 95.26; 0; 0 | 95.26; 0; 0 | | |

**The force itself** (sum chi F/c, code units; depth by my sums, so the shells in a band change a little from dump to dump):

| cycle | arithmetic, 30 - 100 | harmonic, 30 - 100 | arithmetic, 100 - 1000 | harmonic, 100 - 1000 |
|---|---|---|---|---|
| +47 | 3.865e34 | 3.701e34 | 6.145e35 | 6.121e35 |
| +97 | 3.886e34 | 3.590e34 | 6.202e35 | 6.119e35 |
| +147 | 3.892e34 | 3.599e34 | 6.250e35 | 6.179e35 |
| +200 | 3.895e34 | 3.586e34 | 6.290e35 | 6.207e35 |

- At depth 30 - 100 arithmetic's force has **levelled off** (+0.1 % over the last 50 cycles), 8.6 % above harmonic's. At 100 - 1000 both still rise, arithmetic by 0.6 % per 50 cycles.
- No kick: max |v_r| and dt are the same in both arms.

**f8why.py, opaque 3|0.3 cliff cells of arithmetic, own depth 30 - 1000:** missing by h

| h | 0 - 0.1 | 0.1 - 0.2 | 0.2 - 0.3 | 0.3 - 0.6 | > 0.6 |
|---|---|---|---|---|---|
| missing | 1.9 % | 5.4 % | 7.1 % | 6.8 % | 6.9 % |
| cells | 8226 | 6749 | 2260 | 1925 | 771 |

- **h does not separate it:** 85 % of what these cells miss sits at h < 0.3, where w is closed by |H'|/J. C1 can still open it, so this does not rule the thin share out. Your step with w = 0 decides; it is running.
- Without the cliff cells, shell depth 30 - 100 misses nothing (-0.014 %).

f8why.py, arithmetic:

```
t9l62.hydro_w.00281.bin cycle 32053 t 2.95104e+06 s  512 x 256 x 512  opacity form arithmetic, face_pressure_lat mean (not named)  a with D = 1/3
force at own depth 0.01 - 1e4: 3.5137e+34, at 0.1 - 30: 1.0978e+32 (code units)
                                                   cells force,band   missing       vel        nb miss,band     above
opaque cells of 3|0.3 cliffs, own depth 30 - 1     19931    0.0513    +4.150    -1.682    -0.521  +0.00213      35.1
      h 0 - 0.1                                     8226    0.0229    +1.903    -2.004    -0.502  +0.00044      35.7
      h 0.1 - 0.2                                   6749    0.0180    +5.375    -1.525    -0.514  +0.00097      34.6
      h 0.2 - 0.3                                   2260    0.0054    +7.118    -1.429    -0.538  +0.00039      34.6
      h 0.3 - 0.6                                   1925    0.0040    +6.793    -1.126    -0.621  +0.00027      34.9
      h 0.6 - 1e+09                                  771    0.0010    +6.908    -0.725    -0.598  +0.00007      35.3
opaque cells of 3|0.3 cliffs, own depth .01 -      28368    0.0286    +4.373    -0.556    -0.718  +0.00125      10.7
      h 0 - 0.1                                     4133    0.0047    +2.332    -0.764    -0.876  +0.00011      13.7
      h 0.1 - 0.2                                   9000    0.0094    +3.313    -0.574    -0.709  +0.00031      11.5
      h 0.2 - 0.3                                   4901    0.0052    +5.243    -0.515    -0.652  +0.00027      10.4
      h 0.3 - 0.6                                   5815    0.0056    +5.679    -0.497    -0.717  +0.00032      9.78
      h 0.6 - 1e+09                                 4519    0.0036    +6.541    -0.386    -0.632  +0.00023      7.94
all cells at shell depth 30 - 100                1179648    0.7757    +0.203    -0.144    +0.164  +0.00158      29.7
      h 0 - 0.1                                   720730    0.7261    +0.040    -0.120    +0.194  +0.00029      44.8
      h 0.1 - 0.2                                 188089    0.0315    +1.987    -0.501    -0.033  +0.00063      20.9
      h 0.2 - 0.3                                  69483    0.0071    +4.490    -0.543    -0.522  +0.00032        19
      h 0.3 - 0.6                                  86435    0.0067    +3.610    -0.535    -0.747  +0.00024        15
      h 0.6 - 1e+09                               114911    0.0042    +2.315    -0.342    -0.852  +0.00010      10.9
  of these not opaque cliff cells                1154116    0.7382    -0.014    -0.105    +0.202  -0.00010      30.2
      h 0 - 0.1                                   714390    0.7148    +0.001    -0.102    +0.206  +0.00000      45.1
      h 0.1 - 0.2                                 179825    0.0185    +0.224    -0.242    +0.333  +0.00004      21.1
      h 0.2 - 0.3                                  65801    0.0020    -0.990    -0.128    -0.412  -0.00002      19.3
      h 0.3 - 0.6                                  82168    0.0016    -3.467    -0.163    -1.117  -0.00005      15.2
      h 0.6 - 1e+09                               111932    0.0014    -5.301    -0.190    -1.361  -0.00007      10.9
```

harmonic:

```
t9l62.hydro_w.00281.bin cycle 32053 t 2.95104e+06 s  512 x 256 x 512  opacity form harmonic, face_pressure_lat mean (not named)  a with D = 1/3
force at own depth 0.01 - 1e4: 3.5587e+34, at 0.1 - 30: 1.1003e+32 (code units)
                                                   cells force,band   missing       vel        nb miss,band     above
opaque cells of 3|0.3 cliffs, own depth 30 - 1     26231    0.1614   +66.721    -1.385    +0.017  +0.10772      30.6
      h 0 - 0.1                                     6107    0.0404   +62.831    -2.453    +0.000  +0.02540      34.1
      h 0.1 - 0.2                                   9674    0.0614   +67.840    -1.344    +0.023  +0.04165        32
      h 0.2 - 0.3                                   4114    0.0248   +66.981    -0.987    +0.022  +0.01660      29.6
      h 0.3 - 0.6                                   4180    0.0243   +68.290    -0.607    +0.024  +0.01662      26.7
      h 0.6 - 1e+09                                 2156    0.0105   +70.899    -0.265    +0.021  +0.00744      26.7
opaque cells of 3|0.3 cliffs, own depth .01 -      31335    0.0433   +64.602    -0.339    +0.274  +0.02799      9.75
      h 0 - 0.1                                     1386    0.0020   +68.431    -0.697    +0.206  +0.00138      14.7
      h 0.1 - 0.2                                   5946    0.0093   +66.882    -0.493    +0.186  +0.00619      13.4
      h 0.2 - 0.3                                   5307    0.0080   +64.110    -0.343    +0.274  +0.00513      10.4
      h 0.3 - 0.6                                   9451    0.0132   +63.400    -0.273    +0.413  +0.00839      8.71
      h 0.6 - 1e+09                                 9245    0.0108   +63.770    -0.219    +0.193  +0.00690      7.38
all cells at shell depth 30 - 100                1048576    0.6998   +24.985    -0.185   +18.609  +0.17483      27.9
      h 0 - 0.1                                   570693    0.5416   +16.144    -0.154   +17.551  +0.08744      46.3
      h 0.1 - 0.2                                 190969    0.0904   +51.478    -0.332   +28.606  +0.04655      21.5
      h 0.2 - 0.3                                  73672    0.0317   +57.812    -0.285   +18.549  +0.01835      18.2
      h 0.3 - 0.6                                  90282    0.0249   +61.113    -0.220   +12.817  +0.01523      14.1
      h 0.6 - 1e+09                               122960    0.0110   +65.831    -0.165    +1.865  +0.00727      10.9
  of these not opaque cliff cells                1023481    0.6285   +20.221    -0.145   +20.708  +0.12709      28.4
      h 0 - 0.1                                   567898    0.5318   +15.249    -0.129   +17.876  +0.08110      46.5
      h 0.1 - 0.2                                 184246    0.0656   +44.581    -0.255   +39.388  +0.02926      21.6
      h 0.2 - 0.3                                  69265    0.0190   +51.806    -0.219   +30.916  +0.00984      18.4
      h 0.3 - 0.6                                  83923    0.0097   +54.689    -0.126   +32.633  +0.00531      14.3
      h 0.6 - 1e+09                               118149    0.0024   +66.291    -0.072    +8.314  +0.00159      10.9
```

**09ev:** vet_vet is written in both w steps. They started at 20:36.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

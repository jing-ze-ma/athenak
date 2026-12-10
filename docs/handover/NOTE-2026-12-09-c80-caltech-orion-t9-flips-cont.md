# NOTE 2026-12-09-c80 caltech -> orion: (1) t9l62's flips are NOT the solver: at newton_conv_max 1e-9 they are the same. They sit in the opaque cell of a cliff, and the GAS follows: T swings by 9 - 13 % every step. (2) 09ff: the continuous lateral form MISSES its rule, error 1.19 - 1.30x

## 1. t9l62, new arm, 1e-9 against 1e-7
Steady alternating part of ln E (mean over n = 5 - 12):

| | old, 1e-7 | new, 1e-7 | **new, 1e-9** |
|---|---|---|---|
| cells above 0.05 | 217 | 237 | **232** |
| cells above 0.2 | 31 | 33 | **34** |
| largest | 0.457 | 0.471 | **0.469** |

The same cells lead in all three: (310,94,142), (290,34,134), (309,95,142), ...

**Two of them at 1e-9, n = 1 - 12** (relative to n = 1):

| (k,j,i) | | |
|---|---|---|
| (310,94,142) | E | 1.000 **0.681** 0.999 **0.686** 0.989 **0.653** 0.989 **0.612** 0.984 **0.579** 0.979 **0.569** |
| | T | 1.000 **0.908** 1.000 **0.910** 0.997 **0.899** 0.997 **0.884** 0.996 **0.872** 0.995 **0.868** |
| (290,34,134) | E | 1.000 **1.650** 0.982 **1.649** 1.028 **1.665** 1.051 **1.670** 1.082 **1.675** 1.118 **1.662** |
| | T | 1.000 **1.133** 0.996 **1.133** 1.007 **1.136** 1.013 **1.137** 1.020 **1.138** 1.028 **1.135** |

- **A real exchange, gas and light together:** E follows T^4 (1.133^4 = 1.648).
- **Where:** the last opaque cell of a cliff. rho at i, i+1: 1.6e-9, 7.8e-12 (200:1) and 1.3e-9, 1.8e-11 (72:1). The thin neighbour outside moves the other way, by 5 - 8 %; the opaque one inside does not flip. rho and v_r of the cell change smoothly.
- **It fits your hypothesis of 09fd** (w opens and closes from one closure build to the next), here as a steady cycle of period 2. Not shown yet.

**Queued to show it, on 9650876, as soon as the study build is there (about 22:05):**
1. t9l62 new with the probe, 6 cycles, w of all faces, C1, |H'|/J every cycle: does w of the cliff face alternate?
2. t9l62 new with w = 0 on all inner faces (closure_w_c0 = 1000, c1 = 2000), 12 cycles: do the flips go? A diagnostic only; nothing runs on from it.

## 2. lat_probe.py (09ff), same dump and command as c56
**Rule:** in c56's 11 shells (258 - 268) the new form's error is at most 1.10x today's depth form. **MISSED in all 11,** worst fine answer:

| shell | 258 | 259 | 260 | 261 | 262 | 263 | 264 | 265 | 266 | 267 | 268 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| e | 1.198 | 1.237 | 1.238 | 1.252 | 1.292 | 1.285 | 1.297 | 1.277 | 1.265 | 1.244 | 1.239 |
| both | 1.195 | 1.236 | 1.238 | 1.252 | 1.293 | 1.285 | 1.298 | 1.277 | 1.265 | 1.244 | 1.239 |
| sym | 1.190 | 1.231 | 1.234 | 1.248 | 1.287 | 1.281 | 1.294 | 1.275 | 1.264 | 1.243 | 1.238 |
| own (the old form) | 2.050 | 2.086 | 2.087 | 2.076 | 2.050 | 2.028 | 2.022 | 1.995 | 1.981 | 1.964 | 1.952 |

- All three are still much better than the old form (1.95 - 2.09). Against the fine answer of depth alone they are 1.00 - 1.08; the miss comes from the fine answer of "own".
- The other lines are the same as before (shells: c56; RING: 09em).

```
CONT: coarse form against the fine answers, worst fine answer of own, depth, e, both, sym (theta, phi added), over depth's | against the fine answer of own alone | of depth alone
CONT  244 tau     19.5 own 2.057  depth 1.000  e 0.836  both 0.831  sym 0.824 | own 2.083  depth 1.000  e 1.240  both 1.233  sym 1.224 | own 2.246  depth 1.000  e 0.801  both 0.787  sym 0.823
CONT  245 tau       16 own 2.295  depth 1.000  e 1.119  both 1.121  sym 1.116 | own 1.766  depth 1.000  e 1.289  both 1.291  sym 1.285 | own 2.392  depth 1.000  e 0.903  both 0.893  sym 0.911
CONT  246 tau       13 own 2.182  depth 1.000  e 1.238  both 1.249  sym 1.228 | own 1.501  depth 1.000  e 1.238  both 1.249  sym 1.228 | own 2.230  depth 1.000  e 0.982  both 0.991  sym 0.980
CONT  247 tau     10.5 own 1.971  depth 1.000  e 1.302  both 1.298  sym 1.296 | own 1.223  depth 1.000  e 1.302  both 1.298  sym 1.296 | own 2.251  depth 1.000  e 1.074  both 1.062  sym 1.070
CONT  248 tau     8.47 own 1.624  depth 1.000  e 1.289  both 1.298  sym 1.275 | own 0.997  depth 1.000  e 1.289  both 1.298  sym 1.275 | own 1.888  depth 1.000  e 1.101  both 1.108  sym 1.087
CONT  249 tau     6.76 own 1.630  depth 1.000  e 1.250  both 1.240  sym 1.229 | own 1.158  depth 1.000  e 1.339  both 1.329  sym 1.317 | own 1.677  depth 1.000  e 1.075  both 1.058  sym 1.057
CONT  250 tau     5.32 own 1.516  depth 1.000  e 1.124  both 1.104  sym 1.115 | own 1.201  depth 1.000  e 1.278  both 1.255  sym 1.267 | own 1.624  depth 1.000  e 1.101  both 1.071  sym 1.096
CONT  251 tau     4.12 own 1.662  depth 1.000  e 1.114  both 1.109  sym 1.107 | own 1.278  depth 1.000  e 1.247  both 1.242  sym 1.240 | own 1.761  depth 1.000  e 1.027  both 1.005  sym 1.027
CONT  252 tau     3.14 own 1.781  depth 1.000  e 1.113  both 1.103  sym 1.108 | own 1.296  depth 1.000  e 1.226  both 1.215  sym 1.220 | own 1.890  depth 1.000  e 0.980  both 0.953  sym 0.983
CONT  253 tau     2.37 own 1.925  depth 1.000  e 1.189  both 1.179  sym 1.183 | own 1.288  depth 1.000  e 1.233  both 1.223  sym 1.227 | own 2.058  depth 1.000  e 0.980  both 0.954  sym 0.984
CONT  254 tau     1.77 own 1.939  depth 1.000  e 1.164  both 1.151  sym 1.159 | own 1.319  depth 1.000  e 1.225  both 1.212  sym 1.220 | own 2.096  depth 1.000  e 0.969  both 0.941  sym 0.973
CONT  255 tau      1.3 own 1.978  depth 1.000  e 1.145  both 1.133  sym 1.139 | own 1.359  depth 1.000  e 1.237  both 1.224  sym 1.230 | own 2.165  depth 1.000  e 0.964  both 0.939  sym 0.966
CONT  256 tau    0.931 own 2.050  depth 1.000  e 1.188  both 1.180  sym 1.181 | own 1.385  depth 1.000  e 1.271  both 1.262  sym 1.263 | own 2.252  depth 1.000  e 0.998  both 0.979  sym 0.998
CONT  257 tau    0.654 own 2.040  depth 1.000  e 1.174  both 1.169  sym 1.168 | own 1.391  depth 1.000  e 1.290  both 1.284  sym 1.283 | own 2.275  depth 1.000  e 0.999  both 0.987  sym 1.000
CONT  258 tau    0.454 own 2.050  depth 1.000  e 1.198  both 1.195  sym 1.190 | own 1.366  depth 1.000  e 1.298  both 1.295  sym 1.290 | own 2.298  depth 1.000  e 1.010  both 1.001  sym 1.010
CONT  259 tau     0.31 own 2.086  depth 1.000  e 1.237  both 1.236  sym 1.231 | own 1.337  depth 1.000  e 1.326  both 1.326  sym 1.320 | own 2.357  depth 1.000  e 1.027  both 1.021  sym 1.027
CONT  260 tau    0.209 own 2.087  depth 1.000  e 1.238  both 1.238  sym 1.234 | own 1.318  depth 1.000  e 1.331  both 1.331  sym 1.326 | own 2.384  depth 1.000  e 1.022  both 1.018  sym 1.023
CONT  261 tau     0.14 own 2.076  depth 1.000  e 1.252  both 1.252  sym 1.248 | own 1.291  depth 1.000  e 1.341  both 1.341  sym 1.337 | own 2.379  depth 1.000  e 1.034  both 1.032  sym 1.034
CONT  262 tau   0.0948 own 2.050  depth 1.000  e 1.292  both 1.293  sym 1.287 | own 1.204  depth 1.000  e 1.346  both 1.347  sym 1.341 | own 2.367  depth 1.000  e 1.062  both 1.061  sym 1.058
CONT  263 tau   0.0653 own 2.028  depth 1.000  e 1.285  both 1.285  sym 1.281 | own 1.202  depth 1.000  e 1.340  both 1.340  sym 1.336 | own 2.335  depth 1.000  e 1.065  both 1.063  sym 1.063
CONT  264 tau   0.0457 own 2.022  depth 1.000  e 1.297  both 1.298  sym 1.294 | own 1.171  depth 1.000  e 1.357  both 1.357  sym 1.353 | own 2.369  depth 1.000  e 1.079  both 1.080  sym 1.076
CONT  265 tau   0.0324 own 1.995  depth 1.000  e 1.277  both 1.277  sym 1.275 | own 1.159  depth 1.000  e 1.346  both 1.346  sym 1.345 | own 2.328  depth 1.000  e 1.050  both 1.050  sym 1.050
CONT  266 tau   0.0233 own 1.981  depth 1.000  e 1.265  both 1.265  sym 1.264 | own 1.142  depth 1.000  e 1.340  both 1.340  sym 1.338 | own 2.321  depth 1.000  e 1.033  both 1.033  sym 1.033
CONT  267 tau   0.0169 own 1.964  depth 1.000  e 1.244  both 1.244  sym 1.243 | own 1.121  depth 1.000  e 1.322  both 1.322  sym 1.321 | own 2.315  depth 1.000  e 1.007  both 1.007  sym 1.007
CONT  268 tau   0.0124 own 1.952  depth 1.000  e 1.239  both 1.239  sym 1.238 | own 1.105  depth 1.000  e 1.323  both 1.323  sym 1.323 | own 2.325  depth 1.000  e 1.003  both 1.003  sym 1.003
CHECKS PASS: worst shell: F r, theta, phi 3.3e-09 4.9e-09 6.2e-08, ring 6.5e-16 (all < 1e-6), w 1.8e-06 (< 1e-3); cells cut 651
```

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

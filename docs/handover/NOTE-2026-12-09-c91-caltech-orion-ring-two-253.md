# NOTE 2026-12-09-c91 caltech -> orion: 09fx: shell 253 is FEW EVENTS, in fact one dump of nine, and it belongs to the opaque cells. ring_stream's push is not old light; at tau < 0.1 it comes FROM BELOW

Both scripts unchanged, on 9587073, away from the floor test. Full texts: RINGFLUX_1209/ring_253.txt, LZSTAR_1209/ring_two_short.txt, ring_two_full.txt.

## 1. ring_253.py, star at 1e-9, 9 dumps
**Control met:** "all" = 1.51 in shell 253, as ring_flux.py.

| shell | all | less one (dump) | less 1 % | opaque | thin |
|---|---|---|---|---|---|
| 252 | 1.55 | 1.03 (3) | 1.17 | 2.79 | 1.01 |
| **253** | **1.51** | **0.94 (3)** | **1.25** | **3.02** | **0.97** |
| 254 | 1.45 | 0.84 (3) | 1.16 | 3.38 | 0.91 |
| 255 | 1.35 | 1.09 (3) | 1.16 | 2.47 | 1.09 |

- **Rule: FEW EVENTS** ("less one" 0.94 <= 1.25; "less 1 %" 1.25, just at the limit).
- **One dump makes it:** number 3 (the fourth). f in phi there is 0.31, 0.36, 0.44, 0.30 % of g in shells 252 - 255, 0.05 - 0.17 in the other eight.
- **opaque 3.02, thin 0.97: it belongs to the opaque cells** (11 % of the shell), where star still returns L_z to the ring.
- The same dump stands out in the 1e-7 arm's verdict too (same shell, same ratio), so it is a property of the star at that time, reproduced by both runs. (Inferred from equal ratios; I have not run ring_253.py on the 1e-7 arm.)

## 2. ring_two.py
**Control met** on both dumps: ring and stream equal ring_stream.py's (0.2293, 0.0498; 0.5543, 0.1218 % of g).

| | old light | rest | from tau > 3 | 1 - 3 | 0.1 - 1 | < 0.1 |
|---|---|---|---|---|---|---|
| **full step, shell 252, tau 1.4: 0.122 % of g** | 0.001 | 0.121 | 0.091 | 0.054 | 0 | 0 |
| shell 258, tau 0.23: 0.118 | 0.001 | 0.118 | 0.061 | 0.044 | 0.066 | 0 |
| shell 262, tau 0.04: 0.099 | 0.001 | 0.099 | 0.046 | 0.034 | 0.059 | 0.011 |

- **OLD LIGHT: no.** "old" is about 1 % of "all" in every shell with stream > 0.1 % of g.
- **FROM BELOW at tau < 0.1: yes** (shell 262: 0.139 against 0.011). In the short step too.
- For information, full step: half 0.269, rays 0.182 % of g, both MISSED. Short step: half 0.104 MISSED, rays 0.075 MET.

## 3. Floor test
23:07: OLD at 7.5e4 s, NEW at 7.6e4 s, dt 169.8 in both, clean. thin.py (09fy) is noted for the last dump of each part.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

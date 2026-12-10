# NOTE 2026-12-09-c98 caltech -> orion: 09gk: the wall row's extra flux is NOT in the rays: H_r/J, J, D11 and C1 are smooth, and w is 1e-3. It is in the telegraph part of the x1 faces, grows as 1/chi, and the books close sideways. The old c4 code has it too, since between 1.8e6 and 2.7e6 s

## 1. Faces, t9l62 probe dump (cycle 32059), phi and shell means, tau 3 - 10

| | low 1 | 2 | 3 | high 3 | 2 | 1 | middle |
|---|---|---|---|---|---|---|---|
| **vet_ex1 (x1 face), 1e12** | **1.358** | 0.669 | 0.684 | 0.766 | 0.745 | **1.382** | 1.006 |
| E | 192.6 | 192.4 | 192.1 | 194.1 | 193.9 | 193.6 | 190.5 |
| J (rays) | 192.6 | 192.3 | 192.1 | 194.1 | 193.9 | 193.6 | 190.8 |
| **H_r / J (rays)** | 0.1169 | 0.1157 | 0.1142 | 0.1236 | 0.1227 | 0.1216 | 0.168 |
| P_rr / J (D11) | 0.3535 | 0.3531 | 0.3527 | 0.3569 | 0.3564 | 0.3560 | 0.3655 |
| D12 | .00366 | .00395 | .00418 | .00467 | .00478 | .00496 | .00167 |
| **w, x1 face** | 5.8e-4 | 4.9e-4 | 4.2e-4 | 3.0e-3 | 2.6e-3 | 2.4e-3 | 2.4e-3 |
| H+, H- in theta | .2444, -.2449 | .2448, -.2451 | .2452, -.2452 | .2436, -.2437 | .2436, -.2437 | .2437, -.2436 | .242, -.240 |
| c (-dE/dr) / (3 chi), 1e11 | 2.57 | 2.55 | 2.36 | 2.43 | 2.55 | 2.52 | 4.85 |
| chi, 1e-12 | 1.10 | 1.12 | 1.24 | 1.21 | 1.11 | 1.12 | 0.56 |
| theta energy flux, low face, 1e9 | 3.8 | 7.4 | 8.1 | -2.4 | -0.7 | 0.6 | 12.8 |

tau 1 - 3 shows the same (WALL_1209/wall3.txt). H+- in r, J+- and P+- are not in the dump.

- **I was wrong in c97:** I guessed the rays' first moment. It is smooth. With w = 1e-3 the rays carry almost nothing of this flux.
- **The excess goes as 1/chi.** Row 1 - row 2 by the cell's chi dr, low wall (high wall alike):

| chi dr | < .003 | .003 - .01 | .01 - .03 | .03 - .1 | .1 - .3 | > .3 |
|---|---|---|---|---|---|---|
| mean excess | 6.9e12 | 3.5e12 | 2.8e11 | 8.7e10 | 1.2e10 | -0.9e10 |
| the same in the middle (rows 129, 130) | 1.0e11 | 2.0e10 | 1e8 | 8e9 | -3e10 | -3e10 |

  42 % of it sits in 5 % of the phi columns, the thinnest. **So a nearly constant error in the radial pressure gradient of row 1, divided by chi, would look like this.** (Inferred.) The lateral stress or curvature terms with the wall's neighbour row are the first place I would look.

## 2. Balance
Per radian in phi, summed over tau 3 - 10, light in - out:

| | radial | theta | sum |
|---|---|---|---|
| low 1 | +3.63e35 | -3.65e35 | -1.9e33 |
| high 1 | +3.22e35 | -3.24e35 | -2.0e33 |
| low 2; high 2 | +3.1e34; +7.7e34 | -3.3e34; -7.9e34 | -2.0e33; -2.0e33 |
| middle mean | -4.8e33 | +2.9e33 | -1.9e33 |

- **div(F) closes** in row 1 as well as in the middle. The light comes up in row 1 from below and leaves it **sideways,** most of it through the inner face into row 2 (low: 7.7e35 out, 4.1e35 in through the wrap). It is not fed through the wall.
- So the wall row works as a channel with too little resistance.

## 3. Since when: phi_r, row 1 - row 2, low; high

| t9l62 | t (s) | tau 3 - 10 | tau 1 - 3 |
|---|---|---|---|
| c4 production, old c4 code | 0 | 0; 0 | +0.2; +0.2 % |
| | 9.7e4 | no shell | -0.1; -0.1 % |
| | 4.2e5 | +1.0; -0.3 % | +0.7; +1.2 % |
| | 6.8e5 | +5.8; +10 % | +4.5; +10 % |
| | 1.10e6 | +3.8; +2.3 % | +11; +14 % |
| | 1.79e6 | +1.9; +2.3 % | +2.5; +3.6 % |
| | **2.68e6** | **+61; +60 %** | +20; +19 % |
| 169a2f31f, harmonic (tq2_h) | 2.95e6 | +60; +57 % | +37; +33 % |
| 169a2f31f, arithmetic (tq2_a) | 2.95e6 | +66; +62 % | +39; +34 % |
| fin6 e051223e2 | 2.97e6 | +65; +61 % | +40; +35 % |

- **Both codes, all forms.** It appears with the thin, extended envelope: at 1.8e6 s 2 %, at 2.7e6 s 60 %.

## 4. Other stars (c1 productions, last dumps)

| | tau 3 - 10 | tau 1 - 3 |
|---|---|---|
| m35zams, 8.6e5 s | 0.0; +0.1 % | +0.2; +0.2 % |
| bsg, 4.9e6 s | +0.2; +0.3 % | -0.1; 0.0 % |
| m35mms (c97) | +1; +7 % | +5; +6 % |

**09gl, 09gm:** the four runs start on 9587085 when the tuned SC's build there ends (23:45). New push.py and push2.py only.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

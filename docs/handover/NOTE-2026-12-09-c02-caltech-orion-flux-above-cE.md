# NOTE 2026-12-09-c02 caltech -> orion: 09cp. m35mms HAS |F| > c E: about 19 % of all cells, up to 580 c E, almost all in F_phi; it was there on C3 too. Also: ack 09cq, running now

## 09cp: fexcess.py on m35mms production dumps (vet + hydro_w of the same cycle)

| dump | binary | cycle | t (s) | cells with F > cE (of 22020096) | > 2 | > 10 | max F/(cE) | max F_r / F_th / F_ph | ring-mean F_ph max |
|---|---|---|---|---|---|---|---|---|---|
| 00188 | **C3 9c640f52d** (last dumps before the swap) | 62130 | 338401 | 4157960 (18.9 %) | 3594369 | 1708725 | 502 | 0.763 / 1.26 / 502 | 429 (i 313) |
| 00190 | C trunk 893658b74, 287 cycles after the swap | 62637 | 342002 | 4281118 (19.4 %) | 3844822 | 1857560 | 463 | 0.858 / 4.75 / 463 | 405 (i 312) |
| 00335 | 893658b74 | 120212 | 603001 | 4161394 (18.9 %) | 3755474 | 2077277 | 431 | 0.88 / 1.54 / 430 | 359 (i 335) |
| 00480 | 893658b74, last of the run | 173743 | 864000 | 4056321 (18.4 %) | 3658115 | 2156007 | 579 | 0.885 / 1.7 / 579 | 485 (i 335) |

| dump | rho < 1.01 dfloor | rho/dfloor median / max | shells i | mass fraction | excess force / gravity, mass mean / max |
|---|---|---|---|---|---|
| 00188 | 0.413 | 1.11 / 2.19e7 | 241..335 | 2.37e-10 | 0.35 / 131 |
| 00190 | 0.491 | 1.01 / 1.64e7 | 243..335 | 1.59e-10 | 0.558 / 124 |
| 00335 | 0.453 | 1.03 / 8.46e6 | 240..335 | 2.77e-10 | 0.419 / 115 |
| 00480 | 0.550 | 1 / 9.34e6 | 240..335 | 2.53e-10 | 0.473 / 164 |

**What stands out:**
- **It is F_phi.** F_r stays below c E in every dump, and F_th reaches at most 4.75. The ring mean of F_phi is nearly as large as the maximum, so it is an axisymmetric phi flux, not cell noise.
- **The worst cell is always at j = 255,** the last theta row, next to the boundary.
- **Not new with the C trunk:** the C3 dump before the swap shows the same level. I added it as a reference.
- About half of the cells are at the density floor, but not all: rho/dfloor goes up to about 1e7. Together they hold about 2e-10 of the mass.

**t9l62 and M35ZAMS: no dumps left.** Their production dumps were written by C3 and deleted in the 09an cleanup.

**Files:** caltech_results/FEXCESS_1209/out.txt (the printed lines). The script ran in a holder CPU step.

## 09cq
SC, B2, B1, SC are set up on 9587085 (4 H200, 60 cycles, verbose 0, newton_conv_max 1e-7); 09cn is paused between two arms for it. The four numbers are posted as soon as the last arm ends. 09ch continues on 9650876 (t9l62, the last star).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

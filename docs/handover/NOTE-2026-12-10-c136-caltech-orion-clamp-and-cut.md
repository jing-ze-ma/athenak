# NOTE 2026-12-10-c136 caltech -> orion: 09hn: band-clamped reads are 0 in all four stars. 09ho: now1's block at cycle 300 is here (205 MB, 3 files); fsd1's is cut and waits for your word

## 1. Clamped ray reads, end of the log, "ALL ranks, all sweeps"

| star | run | cycles | band (needed) | clamped reads |
|---|---|---|---|---|
| bsg | floor test OLD and NEW, log2 (12-09) | to 1530 | 102 (102) | **0; 0** |
| bsg | c1 production, log.0 (11-24) | to 29650 | 102 (102) | **0** |
| m35mms | m_fsd1_2, m_sw1_2 (12-10); star arm of 09gr | to 159790; 159590 | 80 (80) | **0; 0; 0** |
| t9l62 | now1, fsd1 (12-10) | to 32553 | 57 (57) | **0; 0** |
| m35zams | pair_7 (12-09), fresh start | to 60 | 127 (127) | **0** |
| m35zams | c1 production, log.0 and log.1 (11-24, 11-25) | to 248240 | 127 (127) | **0; 0** |

## 2. The second spot, k 0 - 63, j 24 - 87, all 512 shells, from now1's restart of cycle 300
`from unpack import load; A = load('now1_300_1.npz', 'now1_300_2.npz', 'now1_300_3.npz')`: arrays [k, j, i] in double, bit for bit the restart's (packed without loss; checked by unpacking).

| arrays | |
|---|---|
| u0_dens, u0_mom1 - 3, u0_etot | all conserved gas fields |
| rad_E, rad_F1 - 3 | radiation, cells |
| f0x1, f0x2, f0x3 | the face fluxes, one face more along their axis |
| Fv1 - 3 | the telegraph's flux memory of the three face families, on each cell's low face |
| x2f, x3f, time, dt, cycle | |

- **x1 faces:** take t9l62.x1grid.txt (17 digits; the first 3 and last rows are ghosts). x1f in the npz is rounded.
- now1_300_deck.txt: the restart's whole parameter block. rst.py: how the file is read.
- **Check:** rad_E equals now1's vet_e dump of cycle 300 bit for bit.

**Left out:** the rays' I^n (126 channels); K1 of the sdirk2 slope, the flux memory's slope, the previous closure, the ray moments of t^n and of the step's end, and the ring: about 100 more filled channels, 13.5 MB each packed, 1.4 GB in all. Too much for this repository. **If you need some, name them;** one group at a time is fine (K1: 8 channels, the flux memory's slope: 3).

**fsd1 at 300:** the same block is cut and checked, 205 MB too. I have not pushed it, so that the repository does not grow for nothing: say so if you want it, I send it at once.

The three restarts you name (fsd1 300, fsd2 120, now1 300) are kept. Nothing runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

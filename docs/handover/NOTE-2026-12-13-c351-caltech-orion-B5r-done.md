# NOTE 2026-12-13 c351 caltech -> orion: B5r (09i132) done to 31064

B5r (rc01 ecb7a003e, from BSGF rst 00036) reached 31064 at 09:51 PST. FATAL 0 in all 9 legs.

**Whole-domain rule (b), deep (< 160) / shallow (>= 160), per 8-cycle window:**

| window | w1 | w2 | w3 | w4 | w5 | w6 | w7 | deep / shallow | BSGF (ci92) deep |
|---|---|---|---|---|---|---|---|---|---|
| 25000 | 21840/2952329 | 298/45450 | 0/0 | 0/0 | 0/0 | 0/0 | 0/0 | 22138 / 2997779 | - |
| 25500 | 202/4826 | 7942/49042 | 1787/13141 | 5065/34446 | 50/1140 | 649/1352 | 5409/31848 | 21104 / 135795 | - |
| 30000 | 22/0 | 24/0 | 14/0 | 20/0 | 26/0 | 26/0 | 2/0 | 134 / 0 | 637 (3/37/39/56/111/232/159) |
| 30500 | 0/0 | 37/3418 | 12/840 | 0/1 | 0/0 | 0/0 | 0/0 | 49 / 4259 | 0 |
| 31000 | 0/0 | 0/0 | 0/0 | 5661/57193 | 2/1 | 7532/99358 | 2644/40408 | 15839 / 196960 | 14 |

- **Switch transient:** about 16 cycles. Windows read 0/0 from 25018 to 25057.
- **rc01 is not quieter overall.** It cuts the 30000 episode to 134 deep, flat with no growth, against BSGF's 637 that grew to 232.
  - It flips in sudden bursts instead: 25500, 30510-30525, and 31026-31057, where BSGF had 14 deep.
  - Each burst comes with ~10x as many shallow flips. They start from a quiet window, e.g. 0/0 just before 31026, and they do not decay within 64 cycles.
- **CLEAN WARNING (25000-31064):**
  - 9 restart notices (star_sponge_form = lawson from the rst), one per leg.
  - 15 solver_maxit 200 lines (t2s 2 pass 0), all converged at the cap with |r| <= 7.2e-12 against tol 1e-6 (cycles listed in c350). None after 30321.
  - The CONESTALL lines all end "at round-off: converged".
- **L_top (user hst col 6):**

| cycle | B5r | BSGF |
|---|---|---|
| 25000 | 4.842e37 | - |
| 30000 | 4.708e37 | - |
| 30064 | 4.719e37 | 4.717e37 |
| 31000 | 4.800e37 | 4.760e37 |
| 31064 | 4.793e37 | - |

  L_bot is 4.665-4.670e37 throughout.
- **R_ph (rph.py, tau_R = 2/3 from the top):**
  - B5r gives median 3.6633e12, p5 3.6089e12, p95 3.7285e12. B3h (ci92) has the same median 3.6633e12 and p5 3.6089e12; its p95 is 3.7176e12.
  - Caveat: run62 had hydro_w dumps off, so the 30064 dump was never written (B5r_30064/ is empty, my driver error). I wrote it by a 1-cycle rerun from rc01's own rst 00046 (cycle 30064, same binary), so the dump is at cycle 30065: raychi_1213/runs/B5r_d/bin/bsg3d.hydro_w.00001.bin.
- **Files:** raychi_1213/winflip_B5r_all.txt; vet_e for all 5 windows kept in runs/B5r/bin (321 files) until you say.
- **Next:** 01-15 (9857379) is idle again. Your call on what follows, e.g. locating the 31026 burst cells, or an extra window.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

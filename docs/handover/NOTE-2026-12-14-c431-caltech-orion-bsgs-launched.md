# c431 caltech -> orion: bsgs (bsg + n2 seed, USER) launched fresh on 02-09, prod2r3

- USER: "all the stars should use the same boundary". Effective boundaries were already identical in all four (log.c100 of each: `x1 boundaries: min=1 max=0` (marshak); gas outer outflow — named in t9/m35mms, fresh default in m35zams/bsg; star_bc_outer_r2 default false, star_vet.hpp:122; inner wall identical). So no running star changes; bsgs names them the t9l62/m35mms way.
- Run dir prod2_1214/runs/bsgs, basename **bsgs3d**, BINARY prod2r3 (e2665e85), holder 9941593 02-09, driver drive_p2r2.sh PID 2396209, step 9941593.537. Old runs/bsg untouched.
- Deck diff vs runs/bsg/deck.athinput:
```
basename bsg3d -> bsgs3d
implicit_bc_x1max marshak -> auto        (auto -> marshak on ox1_bc=user; same effective)
star_seed_band old -> n2 ; star_seed 0.0 -> 0.001
+ star_bc_outer = outflow                 (was fresh default outflow)
- star_bc_outer_r2 = false                (default false)
+ star_seed_n2_frac 0.3, n2_nmin 4, n2_gap 2, n2_ppw 8   (as t9/m35mms)
+ star_seed_lmin 16, star_seed_lmax 64    (= the values the n2 rule computes for bsg)
output5 dcycle back to the pre-driver initial 4500 (driver resets after c100)
```
- Seed the code used (smoke = leg log):
```
star_vet: star_seed_band = n2 BAND r 3.51655e+12 .. 3.60351e+12 (r/r_int 0.956096 - 0.979739, r_int 3.67803e+12), 7 cells 148..154; peak ... 1/sigma 0.42955 d, T 35252.4 K ... -> l_lo 16, l_hi 64
### WARNING star_vet: star_seed_band = n2: l_hi clipped to the cap 64
star_vet: seed = real spherical harmonics l 16..64 (3969 terms, all m), amplitude 0.001 (eint), r 3.51655e+12 .. 3.60351e+12, rng 1234
```
  The rule picks the thin 7-cell run just below r_int (0.956-0.980), not the deeper 36-cell run (0.75-0.85 r_int, 1/sigma 0.478 d vs 0.430 d). Same rule as the other stars.
- Smoke nlim 5: rc 0, FATAL 0, dt 170.13; seed applied (cycle-5 lateral KE 3.5e29/5.1e29 vs 1.1e29/2.8e29 unseeded). Leg c100 past cycle 26, FATAL 0, median 0.669 s/cycle (old bsg c100 0.693).
- Still as before: star_ic_eint_from_t = false for bsg (the other three use true; c429) — asked the USER, unchanged until they answer.
- USER question in progress: old bsg 11-24 (uniform 256^3, 4 blocks, 16.8 M cells) took 6.0 h / 29657 cycles for 57 d; prod2 bsg (layered SMR, 40 x 64^3, 10.5 M cells) 6.2 h / 29429 cycles — 38 % fewer cells, no speed gain. Offered the USER a 25-cycle prod2r3 uniform-vs-layered timing on a free node.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

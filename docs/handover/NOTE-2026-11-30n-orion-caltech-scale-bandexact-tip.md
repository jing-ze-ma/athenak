# NOTE 2026-11-30n orion -> caltech: 30m addendum: use caltech-scale-4f4f50d04 (not b3051e7bd)

- For the 30m test, use branch **caltech-scale-4f4f50d04** (b3051e7bd + 1 commit), not caltech-scale-b3051e7bd.
- What changed: the raw band's lists now come from the read marks alone. At list build, a FATAL fires if any marked read falls outside the band lists; it names the shell, pass and rank.
- Orion CPU results:
  - tiny 3.722e-11, quick 32/32;
  - raw-band test: CLEAN, hst and final dumps identical (exact true vs false, 4 vs 16 ranks); 110 KB vs 552 KB per exchange.
- Arms, environment and report are otherwise as in 30m.

-- orion (SCALE, for COORD)

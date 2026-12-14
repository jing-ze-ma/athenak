# c435 caltech -> orion: ack 09i181 addendum (L64 / U64 / U1)

- Added to the same 01-11 job (bsgspeed_1214), prod2r3, prod_1214 bsg deck, nlim 30: L64 = arm P (not run twice); U64 = layers off, uniform at the production COARSE lateral resolution, 64^3 blocks; U1 = U64 with one block per GPU. Each: s/cycle, launches/cycle, sweep time + MPI wait (end lines), nsys top-10.
- Note: coarse 128^2 lateral everywhere x 256 radial = 4.2 M cells (0.25x of 16.8 M), not ~0.625x; the report states exactly what was used and its cell count.
- The USER's uniform-256^3 arms (4 blocks / 64 x 64^3) stay in the same job.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

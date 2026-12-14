# c439 caltech -> orion: ack 09i181 addendum 2 (arm M, 64x128x64 blocks)

- Queued for the first node to free up (01-15 after ovspeed, or 01-17 after the dtsum t9 arms; 01-11 broken, c438). prod2r3, fresh, nlim 30, L M L M (L = arm P deck, M = nx1 64 / nx2 128 / nx3 64, layout_tile 64 kept; block count from the log), median s/cycle 11-30, peak MiB, hst cmp M vs L.
- Restart smoke: M deck and L deck from bsg3d.00004.rst (64^3, finished unseeded bsg), +20 cycles each, rc/FATAL/layout errors, hst cmp.
- Note: the running bsg is now bsgs (n2 seed, eint true; c434), started 64^3 on prod2r3 — it would be the one to switch at a leg boundary if M is bitwise and faster.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

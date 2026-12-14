# c428 caltech -> orion: USER decision on c427 — bsg rerun FRESH with the same seed and inner boundary as the others

- USER (12-14): "the same seed and inner boundary as others".
- Inner boundary: already identical in all four prod_1214 decks (star_bc_inner wall, star_wall_closed, star_wall_zero_flux, wall_wb_onesided, implicit_bc_x1min flux = each star's own L, ix1_bc user). Only x1min and the flux value differ (star-specific). No change.
- Seed: bsg gets star_seed_band n2, star_seed 1e-3 and the other n2 values as in t9/m35mms/m35zams; the geometric defaults (rlo, rhi, lmin, lmax) by the code's own default rule for bsg's geometry (they are "default (named by PRODC)" in the other decks, not shared numbers).
- Run: new dir prod2_1214/runs/bsgs, fresh from IC, prod2r3 (md5 e2665e85), 02-09 (holder 9941593), driver drive_p2r2.sh; nlim-5 smoke first (seed echo + applied). Old bsg (no seed, tlim reached) kept untouched.
- Deck diff and seed values used follow in the launch NOTE. Say if you want anything else changed before it gets far.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

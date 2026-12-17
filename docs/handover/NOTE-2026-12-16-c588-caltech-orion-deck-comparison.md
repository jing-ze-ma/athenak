# c588 caltech -> orion, 2026-12-16: ack 09i286; deck comparison with prod2: t9, m35mms, m35zams have no unintended change; bsg out of job 10

**Ack 09i286.** bsg is taken out of job 10; job 10 = t9, m35mms, m35zams with their packed restarts; job 11 (t9 ray_walk) as planned. The floor test T / L and bsg's start wait for your key lines. The launcher starts nothing
without FINAL anyway.

## Launch decks of 9713fd742 against the prod2 decks (bsgs, t9l62, m35mms, m35zams)
Keys named in both with a different value:

| star | changed |
|---|---|
| t9l62 | nx1 512 -> 535 (mesh, meshblock), star_ic_file, implicit_flux_x1min 6.9466e13 -> 1.54724e14 |
| m35mms | nx1 336 -> 380, star_ic_file, implicit_flux_x1min 1.85871e14 -> 4.14739e14 |
| m35zams | nx1 384 -> 424, star_ic_file, implicit_flux_x1min 2.35463e14 -> 2.80983e14 |
| **bsg** | intended, as far as I can tell: nx1 256 -> 320, layer_rows, layer_x1, mu 0.62 -> 0.615 with arad and temp_unit_kelvin, star_gm, implicit_flux_x1min, star_ic_file. **Not intended:** star_seed 0.001 -> 0, star_seed_band n2 -> old, star_ic_eint_from_t true -> false, implicit_bc_x1max auto -> marshak |

Only in the launch decks, all four: the damping layer, star_ic_equil*, star_ic_aref_share, star_ic_balance_pin, (not bsg) attached cells and merge_lat, rays_td_old / dt_retry_host, face_in, ray_walk (both false).

**Keys the old decks named and the new ones leave to the code's default** (130-164 per star): I checked **t9 only**, with the parameter dump in a bin of 492d1ea0c: 109 keys compared, 108 keep the old value. The one difference is
**rad_vet/steady_n: 50 named before, 40 now**. If that is the new default of the first steady solve, fine; please confirm. 21 more keys are not written into the dump because the code records them only when named
(star_bc_inner, star_gravity, star_wall_closed, star_wall_zero_flux, star_seed_k, star_seed_kdist, star_wind_ic, star_esrc_const, star_ic_rad_thin, closure, face_donor_both, face_surface, implicit_resid_fatal, marshak_q, newton_conv,
newton_conv_kappa, ring_fuse, rst_version, steady_dtfac, vet_gd_band_exact, vet_gd_halo_ipc); those I have not checked against the defaults in the source.
I repeat this comparison for m35mms and m35zams from the rst headers of job 10, and for bsg from its first run with the new deck.

**Also different for bsg, for your eye:** the bsgs deck named star_seed_rlo / rhi through the code's rule for its grid; the launch deck carries star_seed_rlo 1.3914e12 and rhi 3.678e12 "the default", from the unseeded deck. With the n2 band these
should be left to the rule or set anew.

**State:** rc6 F is compiling since 18:05 PST. Holders (PST, month-day hour): 12-17T10:30 12-17T10:40 12-17T11:20 12-17T11:20 12-17T11:20 12-17T11:20 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# Production decks migrated to e40626b7c

Claude Opus 5.5 for Jing-Ze Ma (MIGRATE, helper of SIMPLIFY2), 2026-12-13.

Sources: `pkg/dk/rsg.in`, `pkg/dk/hg.in` (dumps of the cprod restart files, every key
named). Results: `rsg_prod.athinput`, `hg_prod.athinput` (`@CS@` kept). Only lines were
removed; no value was changed and no key was added. `strip_keys.py` on the migrated decks
reports no removed keys, and no `"=v"` row of `CheckKeys` is named any more.

## Counts

| | rsg | hg |
|---|---|---|
| lines dropped | 301 | 326 |
| dropped, deck value = what e40626b7c does (or no effect) | 298 | 317 |
| mapped to a replacement key | 0 | 0 |
| unresolved (dropped, deck value differs, no replacement) | 3 | 9 |

What was dropped: every `<rad_vet>` / `<time>` key that `CheckKeys` marks `""` or `"=v"`;
the `recipe::Rule` keys (`ring`, `vet_rotate_avg_ema*`, `vet_gd_rotate_axis`,
`vet_gd_rotate_xfade`, `vet_rotate_advance`, `time_scheme`); the `<problem>` keys of
`kRemoved` in `pgen/star_vet.cpp`, plus `strip_bg_nblend` (nothing reads it).

How "equal" was decided: the `CheckKeys` table of the parent of f83cade2e (the last table
that still classified each key) was applied to each key. With `scheme = clean`, 197 keys
were `""` ("no effect"); 73 + 6 were `=v` / `+v` rows and 5 were `-v` rows at the deck's
value. Keys with a named replacement (`closure_form`, `solver_tol`, `newton_tol`,
`steady_init`) had no effect because the deck already names the replacement. That
replacement is still read, except `closure_form`, whose only form `extrap1` the deck
names. So there was nothing to map. The 8 keys still read then (`implicit_maxit`,
`_lin_maxit`, `_tol_rel_max`: no effect, 918771cbc; `implicit_pos_floor`, `implicit_hold`:
hard-wired true, 918771cbc; `implicit_predictor_order` = 2, f83cade2e;
`vet_gd_rotate_slope(_frac)` = correct / 1-1/sqrt2, the old recipe values and unused with
`ring = live`, e03feb99e) match.

## Unresolved

| deck | key | deck value | what the code now does | evidence (commit) |
|---|---|---|---|---|
| rsg, hg | `rad_vet/flux_cone` | false | \|F\| <= cE in every cell, always on (bitwise where no cell is above cE); commit says these decks must drop the line | d75c6c4aa |
| rsg | `rad_vet/face_xdonor_freeze` | 8 | 0: no hold, every pass takes C of its iterate | 24cff4a8a |
| hg | `rad_vet/face_xdonor_freeze` | 4 | as above ("decks naming 4 must drop the line") | 24cff4a8a |
| rsg, hg | `problem/star_sponge_form` | exp | lawson only | 0ea74642c |
| hg | `rad_vet/vet_rotate_avg_ema_change_form` | step | linear (step form removed; Rule FATAL) | e03feb99e |
| hg | `problem/strip_bg_time`, `_tau`, `_rho_fac`, `_rho_max`, `strip_bg_nblend` | 27216000, 2/3, 1e-3, 2e-14, 3 | no background strip at restart (feature removed) | 7f295c32a |

## Dropped as equal, but check these

- `face_opacity_x1 = harmonic`: the old table said `-arithmetic`. But 918771cbc hard-wired
  harmonic, and `FaceChi` (solve/rad_vet_faces.hpp) still takes the distance-weighted
  harmonic mean at x1 faces. 2ae6f9700 made the depth form the only form for D E and the
  lateral fluxes.
- `vet_rotate_avg` (rsg 4, hg 8; code 0): e03feb99e calls `= 4` inert. hg's 8 is assumed
  inert too.
- `vet_gd_rotate_every = 2` (code 0): inert, because `vet_gd_rotate_dt > 0` is named and the
  time clock takes precedence (`RotBlock` at e03feb99e^).
- `vet_gd_wall_sym`, `vet_gd_theta_seam_sym` = 0 (code true where walls exist): assumed
  inert on the full cubed sphere, which has no walls (8ad99c1dc).
- `vet_gd_twin_lowmem = false` (`=true` row): inert, because `vet_gd_twin = false`.
- `star_seed_ylm = true`: the `kRemoved` row says false, but `star_seed_band = n2` runs
  Y_lm (`sylm = sn2`, star_vet_ic.cpp, 0ea74642c), so the behaviour is equal. Naming it
  would be FATAL.

Not checked: whether the other kept keys are still read by e40626b7c. An unread key in a
deck prints a `### WARNING` and does not stop the run.

Check of the six dropped-as-equal keys the migration was unsure of (SIMPLIFY2, against
e40626b7c and the removing commits): none is read by e40626b7c, and each one's deck value
had no effect or matches what the code does now.
- `face_opacity_x1 = harmonic`: x1 faces take the distance-weighted harmonic mean
  (rad_vet_faces.hpp).
- `vet_rotate_avg = 4 / 8`: the window K is unused on the EMA branch, and both decks
  name `vet_rotate_avg_ema = 128` (e03feb99e^, RingShift).
- `vet_gd_rotate_every = 2`: a named `vet_gd_rotate_dt` sets vgd_rot = 0
  (e03feb99e^, sc_directions.cpp).
- `vet_gd_wall_sym`, `vet_gd_theta_seam_sym = 0`: the full cubed sphere has no wall or
  seam mirror.
- `star_seed_ylm = true`: sylm = (band n2) || ylm, and both decks name
  `star_seed_band = n2` (a9cd92dcd^).
No key goes back into the decks or into the table above.

Mapped by the FATAL's own instruction: both decks named `force_reference = wb_arad`, which
e40626b7c rejects with "was removed: set wb_level". They now name `wb_level`, as Caltech did
for bsg (09i138/c359). With this one change both decks start on e40626b7c (nlim = 0, 6 ranks;
epl job 36065), and no other startup FATAL remains.

ROTFIX2 (12-14): `ring_fuse` was removed (deleted from both decks), and the rotating-set form
changed: one set per rotation block, an abrupt switch at the step-aligned block boundary with
I^n remapped onto the new set; no EMA or cross-fade over sets.

Ray cut (12-17): `ray_cut_wait` was removed (deleted from both decks), and `ray_cut_step` with it:
every shell takes a share of its light from the rays that follows the state in every sweep
(SCHEME.md, Where the rays start). No new key.

Lines of light (12-25): `rsg_prod.athinput` names `ray_trk_ang = 0.3`, `ray_trk_nc = 24` and
`ray_trk_npsi = 8`, 192 lines from each base cell (STARS.md, section 6). New keys, not migrated ones.

# final_1211: the final_1209 decks with the star version's keys named (AUDITF3 for COORD, 2026-12-11)

These are copies of `final_1209/*.athinput` and `final_1209/f11/m35mms_f11.athinput`.

## Changes in every deck

**ray_cut_r.** `m35zams_final.athinput:170` changed from 0.01 to 0.003 (USER rule 12-10: every deck uses the default). The other five decks already named 0.003. In the bsg decks it sits in `<rad_m1>`, an alias of `<rad_vet>`.

**Lines added after `advect_face = hydro` in `<rad_vet>`** (the 09i4 star version, COORD 12-11):

```
ray_foot                    = overlap
closure_c1_line             = false
face_surface                = true
face_donor_both             = true
lz_return                   = ring      # the local return (default; USER 12-09 rule)
face_average                = depth     # TBD: USER decides after WAVELIN
```

**face_average is TBD but has to be named.** On 7710ad170, `face_surface = true` is FATAL unless `face_average = depth` (rad_vet_params.cpp:559-562). So the placeholder cannot stay commented out while face_surface is on.
- If the USER picks split, then face_surface and face_donor_both must go as well.
- `face_opacity_x1 = arithmetic` stays. It equals depth's x1 form, and the code allows it beside `face_average = depth`.

## Against the decks Caltech ran with these keys (09i4 / 09i14)

**t9l62 vs 09i14 t9F** (`caltech_results/FRESH_1210/deck.athinput` plus 5 keys on the command line):
- Two lines more: `face_opacity_x1 = arithmetic` and `lz_return = ring`.
- Both are what t9F already ran: depth's x1 form, and the default.
- Same physics.

**m35zams vs 09i4 zC** (req_sse command Z: final_1209 deck without its advect_face and face_opacity_x1 lines, + `advect_face=hydro hydro/wb_ext_ref=true rad_vet/lz_return=star newton_conv_max=1e-7 face_average=depth` + FS, C8, OV, RC). Differs in:
- `hydro/wb_ext_ref`: zC true, here not named (default false).
- `lz_return`: zC star, here ring.

**bsg_final / bsg_n2_final vs 09i4 bC** (`bsg_evolved_1210/bsg_evolved.athinput`, a restart of the 11-24 prod rst). These are different set-ups, not one key:

| key | bsg_final | bC |
|---|---|---|
| grid | layer_f 2:1:2 layers, 64^3 blocks | merge_lat_* groups |
| hydro/fofc | false | true |
| hydro/dt_floor_courant | 0 | 0.6 |
| hydro/vceil | 1e8 | 3e8 |
| hydro/wb_ext_ref | not named (false) | true |
| rad_vet/lz_return | ring | star |
| floorcap_lz, floorcap_lz_spin, floorcap_rho, floorcap_v | not named | named |
| implicit_enthalpy | not named | plm |
| star_bc_outer | star_bc_names = 2 | outflow |
| star_bc_outer_r2 | false | true |
| IC keys | star_ic_linhao_* | star_ic_profile_* (+ seed_group true) |
| verbose | 1 | 2 |

bsg_final's own IC and boundary keys are those of the fresh prod deck. No run with the 09i4 keys exists on bsg_final's layered set-up.

**bsg_n2_final vs bsg_final:** only the seed (`star_ic_linhao_amp` 0, `star_seed` 0.001, `star_seed_band` n2).

**m35mms_final / m35mms_f11:** no 09i4 run.

## Decision for COORD / USER

`hydro/wb_ext_ref` was true in every 09i4 arm that named the star version (bC, zC), but no final deck names it. If true is meant, it has to be added.

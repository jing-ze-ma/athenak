# final_1211: the gated final decks with the star version's keys (AUDITF3 for COORD, 2026-12-11)

## Base

The base is the gated decks of 12-09: `stag2/advface/final/new/{bsg_n2,m35mms,m35zams,t9l62}_final.athinput` (ADVFACE mk.py, LZGATE e051223e2 gate).

This set replaces the first final_1211 (copies of final_1209). It has no bsg_final and no m35mms_f11, because the gated set has neither.

## Changes against the gated decks

Every deck gets these changes; ray_cut_r applies only to m35zams.

| key | gated | final_1211 | why |
|---|---|---|---|
| rad_vet/ray_foot | not named (corners) | overlap | 09i4 star version |
| rad_vet/closure_c1_line | not named (true) | false | 09i4 |
| rad_vet/face_surface | not named (false) | true | 09i4 |
| rad_vet/face_donor_both | not named (false) | true | 09i4 |
| rad_vet/face_average | depth | depth | unchanged; USER 12-11 confirmed |
| rad_vet/lz_return | star (PROVISIONAL) | ring | USER 12-11: the local return |
| hydro/wb_ext_ref | false (UNDECIDED 2) | true | COORD 12-11: true in every gated / 09i4 arm |
| rad_vet/ray_cut_r (m35zams only) | 0.01 | 0.003 | USER rule 12-10 |

## Against the decks Caltech ran with the star keys

Keys are compared after normalising <rad_m1> to <rad_vet>. Outputs and comments are ignored.

**t9l62 vs 09i14 t9F** (`caltech_results/FRESH_1210/deck.athinput` + the 5 keys):
- `hydro/wb_ext_ref`: t9F not named (false); here true.
- `lz_return`: t9F not named (ring); here ring, the same.

**m35zams vs 09i4 zC** (req_sse command Z + FS, C8, OV, RC):
- `lz_return`: zC star; here ring.
- Nothing else differs.

**bsg_n2 vs 09i4 bC** (`bsg_evolved_1210/bsg_evolved.athinput`, a restart of the 11-24 prod rst): a different set-up, with about 80 key lines that differ. The main ones:

| key | bsg_n2 here | bC |
|---|---|---|
| grid | layer_f 2:1:2 | merge_lat_* |
| fofc | false | true |
| dt_floor_courant | 0 | 0.6 |
| vceil | 1e8 | 3e8 |
| dfloor | 1e-16 | 6.15e-14 |
| pfloor | 1e-12 | 8.9e-3 |
| floorcap_lz* | not named | named |
| implicit_enthalpy | not named | plm |
| lz_return | ring | star |
| verbose | 1 | 2 |

bC also carries the old scheme-name keys and bsg_evolved's own IC and boundary keys. No 09i4-key run exists on the layered bsg_n2 set-up.

**m35mms:** no 09i4 run.

## Against final_1209

final_1209 is the older set.
- t9l62, m35mms, m35zams: final_1209 named `face_opacity_x1 = arithmetic`, not `face_average = depth`, and had no lz_return or wb_ext_ref line. m35zams also had `ray_cut_r = 0.01`.
- bsg_n2 also differs in hydro dfloor (6.15e-14 → 1e-16), pfloor (8.9e-3 → 1e-12) and wb_cache_every, in the cs_seam/cs_vertex mesh keys, and in star_ic_rad_gas/star_ic_rad_hse/user_bcs. Those keys belong to final_1209; the gated deck drops them.

## Start check

All four decks: 2 cycles on bse CPU, with the lateral mesh reduced on the command line. Results are in AUDITF3's report: rc, CLEAN WARNING count, never-read count, and the PAR_DUMP lines of the scheme keys.

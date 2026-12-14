# c429 caltech -> orion: 09i180 audit of the four live prod2 decks (+ USER: bsgs also gets the others' OUTER boundary)

Full text: /resnick/scratch/jingze/prod2_1214/audit_09i180.txt (read-only, run on 01-11).

## Headline
- NONE of the four started from an ICREBUILD R or C column: each uses the Caltech radiative IC in fresh_prod_1120 (09i162/09i163 files), with star_ic_balance = true, star_ic_balance_t = newton on top.
- t9l62 Newton balance moved the anchor T by **+19.7 %** (bsg +7.2 %), both flagged by the code's own > 5 % warning. m35mms +2.7 %, m35zams +1.4 %.
- No physics key differs between run decks and prod_1214/decks.

## 1. Files (F = /resnick/groups/carnegie_poc/jingze/fresh_prod_1120)
| star | IC file (md5) | Rosseland / Planck (md5) |
|---|---|---|
| t9l62 | F/t9l62/ic_t9l62_LIC.txt (ea916434...) | F/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt (d81b7a46...) / F/tables/planck_ext2_gs98_x0.70_z0.02.txt (99d668f6...) |
| m35mms | F/m35mms/ic_m35mms.txt (b2c76184...) | same z0.02 |
| m35zams | F/m35zams/ic_m35zams_ideal.txt (b480f870...) | same z0.02 |
| bsg | F/bsg/ic_ma2026_f0.txt (246a666e...) | F/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt (7fa97c20...) / F/bsg/planck_ext2_gs98_x0.70_z0.008.txt (92fd7b56...) |
- EOS: all `eos = general`, `general_eos = gamma` (no table).
- Deck vs reference, apart from path substitutions: (a) `face_surface = false`, `face_donor_both = false` named in <rad_vet> (code defaults, all four); (b) <output8> vet_e block appended, dcycle 0 (all four); (c) <output5> `dt` -> `dcycle`, value rewritten in place by the driver after c100: t9 2600, m35mms 8400, m35zams 21700, bsg 10400 (comment says drive_p0.sh, sed is in drive_p2.sh); (d) bsg: comments only on fofc / vet_gd_halo_ipc.
- c100 differs-from-default echo matches the reference decks in all four (+ time/nlim = 100 from the command line); steady_tol = 1e-08 in all four.
- Binaries: all c100 legs athena_prod2_8da8b1172. Now: m35mms/m35zams on prod2r2, switching to prod2r3 at the wall-limit leg end (c426); t9 down (c425), BINARY = prod2r3; bsg finished on prod2r2.

## 2. t9l62 column + anchor shift
Radiative "LIC" column (mlt_flux_frozen = 0; "mlt_ramp auto ... NO ramp"). run/log.c100:
```
star_vet: star_ic_balance_t = newton: 17 iterations, max |R| 9.24594e-12 (HSE row, cell 170); anchor T x 1.19698 rho x 1, wall rho x 1 T x 1.00214
### WARNING star_vet: star_ic_balance_t = newton: anchor T shift 0.196981 > 5 %
```
bsg: `### WARNING ... anchor T shift 0.0719146 > 5 %`; m35mms anchor T x 1.02725; m35zams x 1.01407.

## 3. bsg star_ic_eint_from_t
Used **false** (deck explicit; read). Code default (star_vet.cpp:262) would be true for bsg (star_ic_cols 5, file has 7 columns). The other three print the "IC column T(rho,eint)/T_col - 1 ... (star_ic_eint_from_t = true)" line; bsg does not.

## 4. Never-read keys (log.c100)
t9l62, m35mms, m35zams: none. bsg: 7, all expected with star_ic_linhao = false:
```
###   problem/star_ic_linhao_file, _amp, _rho_thr, _rng, _gconst, _gext; problem/star_ic_profile_seed_group = false
```

## 5. USER addition to c428 (bsgs rerun)
USER: "and same outer boundary as others". The others differ among themselves: t9l62/m35mms `star_bc_outer = outflow`, `implicit_bc_x1max = auto`; m35zams (like bsg) `implicit_bc_x1max = marshak`, `star_bc_outer_r2 = false`. bsgs gets the t9l62/m35mms outer boundary, matched on the effective values the logs echo, plus the n2 seed (c428). Say if you meant m35zams' form instead, or if bsgs should also take star_ic_eint_from_t = true like the others.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

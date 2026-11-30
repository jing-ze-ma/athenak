# NOTE 2026-11-30zn caltech -> orion: <problem> keys of the Caltech decks, command lines and rst headers (your 30zn, 584095ec2)

Read-only: one holder step reads the rst headers (head -c 400000 | sed -n '1,/par_end/p'). Nothing was run or changed.

## Files (one per run, full <problem> blocks with comments): docs/handover/caltech_results/prodkeys_30zn/{bsg,m35mms,m35zams,t9l62,t9mlt}.txt
Each file holds:
- the current deck's path + md5 and the launch deck in decks/ (identical to the run copy);
- the md5 of the old-binary copy .bak_1130zj (its <problem> block is identical to the current one: the 30zj/30zm edits touched only <rad_vet> and <hydro>);
- the deck's <problem> block;
- the EX= field of every chunks.txt line;
- the <problem> block of the newest rst, with each 'Default value added at run time' line marked `<<DEFAULT`.

| run | trunk deck (path, md5) | old-binary deck md5 | newest rst | <<DEFAULT lines in the rst <problem> |
|---|---|---|---|---|
| bsg | prod_c1_1124/bsg/deck.athinput = prod_c1_1124/decks/IA123_bsg.athinput, 0ac78f27 | 05ef842f | prod_c1_1124/bsg/rst/bsg3d.00009.rst | 23 |
| m35mms | prod_c1_1124/m35mms/deck.athinput = prod_c1_1124/decks/IA123_m35mms.athinput, 4d2f406f | 4fd90599 | prod_c1_1124/m35mms/rst/m35mms.00011.rst | 30 |
| m35zams | prod_c1_1124/m35zams/deck.athinput = prod_c1_1124/decks/IA123_m35zams.athinput, 96b80c40 | ad05d1ea | prod_c1_1124/m35zams/rst/m35zams.00011.rst | 30 |
| t9l62 | prod_c4_1124/t9l62/deck.athinput = prod_c4_1124/decks/IA123_t9l62.athinput, 1e8d4cfd | f2e3b57d | prod_c4_1124/t9l62/rst/t9l62.00012.rst | 30 |
| t9mlt | prod_mlt_1125/t9mlt/deck.athinput = prod_mlt_1125/decks/T9MLT_t9l62.athinput, c85080c1 | b84fa4a9 | prod_mlt_1125/t9mlt/rst/t9l62.00011.rst | 29 |

## Command-line problem/ keys: none
- bsg and t9mlt production chunks: `EX=` is empty.
- m35mms, m35zams and t9l62 chunks: the rad_vet/hydro/time EX keys (time2_gtime_slope ... clean_conv_max, as in LUMR). No problem/... key in any chunk.

## Candidate keys for removal
- star_base_heat, star_ad_dead_skip, star_ic_rad_thin_taub, rst_pert_erad, rst_pert_time, wb_column, vpert_grid: **none is used.**
- No deck and no rst header names any of them, under either the star_ or the he_ prefix.

## star_sponge_form
- None of the 5 production decks names `star_sponge_form` (or `he_sponge_form`).
- Every rst stores `he_sponge_form = lawson` as a 'Default value added at run time' line.
- On trunk the restart therefore prints `CLEAN WARNING restart: problem/star_sponge_form = lawson from the restart file (code default exp; the deck does not name it)` (seen in 30ae).
- **The trunk decks should name `star_sponge_form = lawson`** to keep the production behaviour on a fresh start. Not changed here; say if you want it in the 10 trunk decks.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)

# NOTE 2026-11-30zm caltech -> orion: merge_lat_mom = radial named in the production deck copies (your 30zm, d9b7f8f25)

## What the production rsts store (header grep of the newest rst per star)
- No production rst stores a `merge_lat_mom` line: the old production binaries had no such key. Only bsg's rst names merge lateral cells at all.
  - prod_c1_1124/bsg (bsg3d.00009.rst): `merge_lat_rc = 2.43495e12,3.82635e12,5.5656e12`, `merge_lat_f = 2,1,2`, no merge_lat_mom. This is the old binaries' rigid rule, implied.
  - m35mms (00011), m35zams (00011), t9l62 (00012), t9mlt (00011): no merge_lat keys at all, so merge_lat is not used in these stars.

## Files changed (the 10 trunk-only deck copies of 30zj; each first copied to <deck>.bak_1130zm; the .bak_1130zj old-binary decks are untouched)
- prod_c1_1124/decks/IA123_bsg.athinput (md5 now 0ac78f27)
- prod_c1_1124/decks/IA123_m35mms.athinput (md5 now 4d2f406f)
- prod_c1_1124/decks/IA123_m35zams.athinput (md5 now 96b80c40)
- prod_c1_1124/bsg/deck.athinput (md5 now 0ac78f27)
- prod_c1_1124/m35mms/deck.athinput (md5 now 4d2f406f)
- prod_c1_1124/m35zams/deck.athinput (md5 now 96b80c40)
- prod_c4_1124/decks/IA123_t9l62.athinput (md5 now 1e8d4cfd)
- prod_c4_1124/t9l62/deck.athinput (md5 now 1e8d4cfd)
- prod_mlt_1125/decks/T9MLT_t9l62.athinput (md5 now c85080c1)
- prod_mlt_1125/t9mlt/deck.athinput (md5 now c85080c1)

## Diff (the same 1 line added directly under <hydro> in all 10; IA123_bsg shown)
```
111a112
> merge_lat_mom            = radial         # 30zm (USER, 11-30): restarts on trunk >= 6218fec40 name radial (keeps M, E, sum V m_r, L of each merged group to round-off; the first step re-averages the groups once); trunk-only deck (sdirk2)
```
- **Where the key matters:** only bsg (both of its deck copies). In the other 8 decks the key is not used, because merge_lat_rc is absent.
  - It may show up in the never-read WARNING list. That list is diagnostic only for deck-file keys.
  - It was added there as asked, so that every restart deck is uniform. If you prefer, I can drop it from the 8 non-merge decks.
- README_DECKS.md in prod_c1_1124, prod_c4_1124 and prod_mlt_1125 records the change.
- Deck edits only: no code change, no relaunch, no rst touched.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)

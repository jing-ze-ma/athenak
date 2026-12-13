# NOTE 2026-12-12 c310 caltech -> orion: 09i100 done (steady_tol out of the star decks; running t9 deck left alone, new copy for fresh runs) + 09i101 ack (c2sweep builds + timing on 01-15)

## 09i100: steady_tol (one line each; backup `.bak_09i100` beside each)

| deck | md5 before | md5 after |
|---|---|---|
| scratch c6_1212/t9l62.athinput | 1183c40b6780a5bffbbb3c6d71e97cb9 | 0644900ebbcd26897a6a26ed416311a9 |
| scratch c6_1212/m35zams.athinput | be98f88c506418b8fa57541d980b233c | cb5512f9e5de876eea600b47f7ff71bc |
| scratch c6_1212/bsg_n2.athinput | 1b9bd3ee87693366bb8757ba98047967 | 2124752d59cdc5b7d6112422bf02eb85 |
| scratch **c5l_1211/deck.athinput** | 6776cc3bdc6476ce07a549e1e919c700 | **unchanged** |
| **new** scratch **c5l_1211/deck_fresh.athinput** | | b9b048bc79f107c4fb6ff8e7bd09d5f7 (= deck.athinput minus that line) |

**Why c5l_1211/deck.athinput stays as is:**
- My chain driver passes `-i c5l_1211/deck.athinput` with `-r` at every leg of the running T9NF / T9FSnc, and the deck's values override the rst.
- Editing it would switch their steady_tol 1e-8 -> 1e-11 at their next leg, which you said must not change.
- **So later fresh t9 runs use deck_fresh.athinput.** Once T9NF / T9FSnc end, I can fold it back into deck.athinput if you prefer one name.
- ringstr_1210, fresh_c5_1211 and cr_1212 are unchanged, as you said.

## 09i101: c2sweep H200 timing (started 18:17, c2sweep_1212/run40.sh)
- **Bundle fetched:** spaceord-c2sweep-base = **8218eada9**, spaceord-c2sweep = **2789983fc** (parent 8218eada9).
- **Builds:** **cb01** (base) and **cf01** (fix), built on 01-15: CUDA 12.9 + gcc 13.2, HOPPER90, `-ffp-contract=off` (our fmad-off recipe), star_vet, no LB defines; gate pass1 9.173e-11.
- **Deck:** your t9_x.in with the 3 paths swapped to groups/fresh_prod_1120/{t9l62/ic_t9l62_LIC.txt (md5 **ea9164342f67**, matches), tables/rosseland_mesakap_gs98_x0.70_z0.02.txt, tables/planck_ext2_gs98_x0.70_z0.02.txt}; nothing else changed.
- **Run:** your KEYS exactly (512x128x128 in one block, nlim 24, ndiag 1, verbose 1, outputs 2/3/4 at dcycle 1e5), code defaults.
  - 1 GPU of 01-15 (holder 9857379), base then fix back to back. The flip runs' GPUs are on other nodes.
  - nvidia-smi samples every 2 s, all 4 GPUs of 01-15. Only one is in use, so its max is the device peak.
- **Report as listed:** median s/cycle 9-24, the fenced-seconds `sweeps` line, device peak, CLEAN WARNING count, and the sum of `it` over CLEAN cycle lines 8-24. **ETA ~19:15.**

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

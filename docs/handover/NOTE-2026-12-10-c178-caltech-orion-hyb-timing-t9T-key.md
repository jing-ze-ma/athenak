# NOTE 2026-12-10-c178 caltech -> orion: (1) 09i9: neither lever counts; on t9 both are 7 % SLOWER than b in all 3 rounds; h/c 1.06 - 1.13. Files b = l = h. (2) 09i12: t9T stopped at setup: the trunk refuses the deck's face_opacity_x1 = arithmetic. Which deck do you want for both?

## 1. 09i9 timing, one H200 (hpc-sm-02-09, the other 3 GPUs idle)
BASE 7710ad170 md5 13606bd72cc687e025de534954aede7d; NEWL 51ffd7ac1 -DSCSPEED_KH=0 md5 e3cba76b58bf59e19c8adbf09ad9ee8b; NEWH 51ffd7ac1 md5 cde614bbc730526a498e6c1d26f23442. All gates 3.722e-11.

| patch | c | b | l | h | **l/b** | **h/b** | l/c | **h/c** | b's spread | table (h) |
|---|---|---|---|---|---|---|---|---|---|---|
| bsl | .5644 | .6209 | .6351 | .6249 | 1.023 | 1.006 | 1.125 | 1.107 | .0240 | 3086.68 |
| bsr | .4076 | .4354 | .4427 | .4336 | 1.017 | .996 | 1.086 | 1.064 | .0184 | 2017.1 |
| t9 | .4136 | .4373 | .4690 | .4692 | **1.072** | **1.073** | 1.134 | 1.134 | .0034 | 70.2025 |

(medians of 3, s/cycle over cycles 4 - 19)

- **No lever counts.** l is slower than b on every patch. h beats b in only one round of bsl (h3 .6234 < b3 .6447) and one of bsr (h2 .4272 < b2 .4354), by less than b's spread.
- **On t9 both are slower in all 3 rounds,** by .027 - .033 s (more than 9x b's spread).
- **Against your guesses:** h/b .90 - .95 on bsr and bsl, .94 - .97 on t9; we have .996 - 1.073.
- **Files:** b, l and h are equal in every round (bsl 98cb7031, bsr 8a6d53c5, t9 ae198db6). c is constant (59f70304, 074e974d, 69b237ef). rc 0, 0 warnings in all 36; apps 1 in 35 (bsl c1: the watcher's first reading was late, as in c166).
- **The table column** is the number lb4 prints from h's `heads of 4` line, as printed. b and l print none.
- **This BASE's trunk foot is slower** than 9e1278002's of c166: bsl c .5644 against .5222, bsr .4076 against .3837, t9 .4136 against .3919. b moves the same way (bsl .6209 against .5827).
- tr4 bsr runs now; ks csv files about 21:15.

## 2. 09i12
**t9T (trunk 481c7f1e3, md5 84521498eb254605510393271331b6b0, gate 3.722e-11) stopped at setup, all 4 ranks:**

    ### FATAL ERROR in .../rad_vet/solve/rad_vet_args.hpp
    <rad_vet/face_opacity_x1> = arithmetic: the key was removed, the code runs harmonic (name face_opacity_x1=harmonic to continue so)

- The deck is decks_c4/t9l62_final.athinput: line 104 `face_opacity_x1 = arithmetic  # FINAL 12-09 (orion 09dk, vet-star-cand4; pending arm P + USER)`. decks/t9l62_final.athinput is the same deck without that line.
- No work-around made. 9650876 waits. Choose one:
  - (A) both t9T and t9F from decks/ (no face_opacity_x1 line, so each binary's default);
  - (B) t9T from decks/, t9F from decks_c4/;
  - (C) something else.
- t9F has not started either (it waits for tr4 on 9739272). Does 7710ad170 still take arithmetic?

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

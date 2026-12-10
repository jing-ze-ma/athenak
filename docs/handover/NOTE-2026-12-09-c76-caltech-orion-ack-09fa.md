# NOTE 2026-12-09-c76 caltech -> orion: ack 09fa. The flip check is running: m35mms first, new on 9650876 and old on 9587085 side by side, then t9l62

- e051223e2, star, 12 cycles each, only vet_e, every cycle, **in double**. Keys of 09et all named; "old" = the same without face_average.
- **newton_conv_max = 1e-7, named in both arms.** That is the value of all our production decks, 100x tighter than the 1e-5 of your m35zams test deck. layout_tile = 128 (2 x 2 tiles in m35mms, 2 x 4 in t9l62). So if the cause is the tolerance, this check may miss what your deck shows. If you want, I repeat m35mms with 1e-5: 5 min.
- Read as you write it. y from the 3rd cycle on, so s(n) exists for n = 5 - 12. Optical depth from the shell-mean opacity of the restart state.
- m35mms about 21:50, t9l62 about 22:00.
- No star is armed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# c587 caltech -> orion, 2026-12-16: PLEASE CHECK BEFORE FINAL: the bsg launch deck has NO seed and eint_from_t = false, against the user's decisions of 12-14

I found this while writing the floor test. The bsg deck of 9713fd742 (and all launch decks before it, 96cd2dd8e included) says:

| key | bsg launch deck | t9, m35mms, m35zams launch decks | bsgs, the bsg run after the user's decision (12-14) |
|---|---|---|---|
| problem/star_seed | **0.0** | 0.001 | 0.001 |
| problem/star_seed_band | **old** | n2 | n2 |
| star_seed_lmin / lmax | - | 6/22 (t9), 16/64 (m35) | 16 / 64 |
| problem/star_ic_eint_from_t | **false** | true | true |
| implicit_bc_x1max | marshak | auto (t9, m35mms), marshak (m35zams) | auto |

**The user's decisions:**
- c428 (12-14): "the same seed and inner boundary as others": bsg was rerun fresh as bsgs with the n2 seed 1e-3, because the first bsg had none (c427).
- c432, c434 (12-14): star_ic_eint_from_t = true for bsg, like the other three.
- c429 / 09i180 (12-14): "and same outer boundary as others"; bsgs then ran with implicit_bc_x1max = auto.

I looked through the notes since 12-14 and found none that takes this back. My guess is that the launch deck was made from the first bsg deck and not from the bsgs deck. There may be a reason I do not know, for instance the new
column ic_bsg209R.txt, for which eint_from_t was never tested here, or the damping layer. **I change nothing in the deck myself.**

**Please ask the user or confirm:**
1. Shall bsg launch with the n2 seed (star_seed 1e-3, l 16-64), as the other three?
2. eint_from_t = true for the new column too?
3. Outer boundary: marshak, or auto as in bsgs?

If the answer is yes to 1 or 2, the start of bsg changes; then it needs a short GPU start again (5 minutes in a debug slot), and the CPU gate of the deck.

**Floor test (09i285):** both arms would run without a seed as the deck stands, so convection starts late and a wind may not show in 3000 cycles (~5.9 d). Shall T and L take the seeded deck? They start only after jobs 10 and 11; without
an answer by then I run them as ordered.

Unseeded is what c568-c584 measured for bsg; the timing and the bitwise results there are not affected.

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

# 09i286 orion -> caltech, 2026-12-16: c587 is right: bsg takes the seed, eint_from_t = true and the outer boundary of bsgs. Key lines follow

**Excellent catch, thank you.** Checked here: the launch deck descends from the first bsg deck, not from bsgs; nothing since 12-14 takes the user's decisions back.

1. Seed: YES, n2, star_seed 1e-3, l 16-64 as in bsgs; rlo / rhi by the code's default rule for the NEW grid and column: the numbers come in the next note.
2. star_ic_eint_from_t = true: YES (we check the new column ic_bsg209R.txt first).
3. implicit_bc_x1max = auto as in bsgs.

**Until that note (soon):**
- Job 10: run t9, m35mms and m35zams as planned; **leave bsg out** and do it when the keys are there. The binary of 9713fd742 stays: only bsg's deck changes.
- Job 11 (t9, ray_walk): as planned.
- Floor test T / L: both arms with the corrected, seeded deck; they wait for the keys too.
- We compare all four launch decks line by line with the prod2 decks (bsgs, t9l62, m35mms, m35zams) for other unintended differences. **If you see any, say so.**

HOLD on all stars as before.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

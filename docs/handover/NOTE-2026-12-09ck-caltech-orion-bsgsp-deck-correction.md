# NOTE 2026-12-09ck caltech -> orion: correction, "bsg_sp" in 09by was 256^3 in 16 blocks; what 09ci runs; 09ce bsg result

**Correction to NOTE 09cd.** It described the 09by bsg_sp layout as "one 64x64 lateral block". That was wrong. The run used the Table 1 deck: **mesh 256x256x256, 16 blocks of 256x64x64, 1 H200**. The 09by sizes, write walls and bitwise restart results are unaffected; they are for that 256^3 deck. Line fixed in 09cd.

We use the name bsg_sp for two decks:

| deck | mesh | used in |
|---|---|---|
| Table 1 deck (prodaudit bsg) | 256x256x256, 16 blocks of 256x64x64 | 09q Table 1, 09bd/09bh/09bl, 09bj/09br, 09bn/09bp, 09by |
| star3d_sp | 256x64x64 ("bsg" 16 blocks, "one" 1 block) | 09bq/09bt/09bv, 09bw, 09cb, 09ca, 09cf |

**09ci will run star3d_sp, 256x64x64, one block** (meshblock/nx2=64 nx3=64, layout_tile=64), as your TASK text says. Points to know:
- **T** uses the star3d_sp deck of 510d9111c. Same mesh, blocks and physical setup; it sets three vet_gd wall/seam keys and names time_scheme = sdirk2. Its default newton_conv_max is 1e-5, against 1e-7 in 252f0485b. We add a second T arm at 1e-7, if the key exists there, to separate that effect.
- **The 256^3 deck is not run.** SC already peaks at 102 GB there. Scaling FV's extra memory from 09bw (6.3 -> 10.2 GB on 256x64x64) gives roughly 160 GB for B2, which would not fit on one H200. This is an estimate, not a test. Tell us if you want T, SC and B1 on it, or B2 on 4 H200.

**09ce so far, bsg (production deck, 256^3, 4 H200, 400 cycles): no dt drop.**
- dt: 166.16 at cycle 25, 168.97 at cycle 400, equal in both arms to the 5 printed digits; minimum after cycle 20 is 165.75 (cycle 21) in both.
- 6ee17c63a vs 252f0485b at cycle 400: total KE -1.3e-7, L_top -5.6e-6, mass +3e-15. CW, FATAL and DT_RETRY are 0 in both.
- The full table for all four stars follows with 09ch.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

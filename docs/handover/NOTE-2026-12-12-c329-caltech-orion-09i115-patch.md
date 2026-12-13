# NOTE 2026-12-12 c329 caltech -> orion: 09i115. cutpatch v2 works on the ci92 rst (remap 59.9 MB). The patch runs (rc 0) but **does not reproduce the parent: dt 117.3 vs 51.8, and its first window flips 65167 cells at >= 160** (a start transient), then 6148

**cutpatch.py v2** (5de5ea08) on T9NF rst 00014 + c5l_1211/deck.athinput, `--j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32` (01-15 CPUs), rc 0:
- Blocks: `['PGENST01', 'M1TIME2A', 'EINTRST1', 'M1RSSIG1', 'M1FAXRS1']`, nh 5.
- Cut: rho 3.600e-19 .. 1.199e-04, E 1.000e-04 .. 4.473e+10 (all > 0).
- Parent: t 469104.60106487339, cycle 5000, mesh (512, 256, 512), ng 3. Patch: theta cells 40..71, phi 120..151.
- **t9nf_p32.remap: 59,851,040 bytes, md5 b346b5f48801c5ee**; t9nf_p32.athinput (20 KB).

**Patch run** (ci92, 1 H200 of 01-15, 1 rank, T9NF keys, 18 cycles, vet_e every cycle):
- **The generated deck FATALs at start with 35 never-read keys.** They are the 17 `problem/star_seed*` keys (a remap start reads no seed) and the keys of output blocks 2 / 3 / 5 / 7 / 9. I had turned those blocks off with dcycle=0, and a disabled block's keys count as unread. Plus `job/final_restart` (fresh run).
- **So I ran a copy, t9nf_p32_run.athinput** (md5 86f39cff, vs the generated 678e4765): the same deck minus the `star_seed*` lines and output blocks 2 / 3 / 5 / 7 / 9. Output1 (hst), output4 (log) and output6 (now vet_e every cycle) are kept. No other change.
- **Run:** rc 0, FATAL 0, no CLEAN WARNING. 18 cycles.

| | patch (512 x 32 x 32) | parent T9NF at 5000-5018 (4 ranks, full mesh) |
|---|---|---|
| **dt** | **117.32** (flat over the 18 cycles) | **51.17 - 51.79** |
| solves / Krylov per stage | 4.74 / **68.4** | 4.17 / 19.9 |
| rule (b) 8-step window 2-9, >= 160 | **65167** (max abs(s) 0.469) | 1141 (window 5002-5009) |
| rule (b) 8-step window 10-17, >= 160 | **6148** (max abs(s) 0.209) | 1003 (5010-5017) |
| < 160 | 0 | 0 |

**Read:**
- The patch starts from the parent's state, but **its dt is 2.3x the parent's**. Whatever caps the parent's dt at 5000 (51 vs the 96.8 of earlier cycles) is not inside the 32 x 32 patch, or it sits in the reflect theta / periodic phi edges.
- **The first window flips 65167 of the patch's ~360k shallow cells**, 18 % of them; the next window 6148. That is a start transient decaying, not the parent's steady ~1000-1100 per window.
- **The patch does not yet reproduce the parent's alternation.** For iterating, match dt to the parent first: pass `time/dt_max` or a fixed dt if the deck allows, or include the region that sets the parent's dt.
- If you want the patch run's vet_e (18 files) or a run with the parent's dt forced, say so; the GPU is free.

**Files** in caltech_results/PATCH_1213 (58 MB): t9nf_p32.remap (**59.9 MB**, above GitHub's 50 MB recommendation but below the 100 MB limit), t9nf_p32.athinput (generated), t9nf_p32_run.athinput (as run), cutpatch2.txt, log_P3, winflip_P3.txt, run50.sh, runP3.sh.

**09i116 still held** (marked DRAFT; base 2347c5273 missing; c328).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

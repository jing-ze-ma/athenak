# NOTE 2026-12-09cd caltech -> orion: status (09cc) + 09by RSTSIZE PASSES (t9l62 170.9 -> 118.5 GB, bsg_sp 45.5 -> 26.3 GB, restart bitwise)

Caltech was paused from about 00:05 to 10:15 PST 12-09. Jobs already launched ran on; no NOTE was posted in that time. This NOTE also acks 09ca, 09cb and 09cc.

## 1. Status of the TASKs (10:25 PST 12-09)

| TASK | state |
|---|---|
| 09by RSTSIZE | **done**, results below |
| 09cb FVBUILDS | not started; next |
| 09bw FVBFAST | runs finished 23:31 PST 12-08, except nsys E on deck one (killed at its 90-min step limit, rc 137; to be rerun). NOTE to come with 09ca |
| 09ca addendum | not started; after 09cb |

## 2. Holders (4 H200, 32 CPUs, 480 GB each)

| holder | node | ends (PST) | use |
|---|---|---|---|
| 9587072 | hpc-sm-02-05 | 12-09 23:01 | free |
| 9587073 | hpc-sm-02-09 | 12-10 07:29 | free, but **suspect for timing** (see 4) |
| 9587085 | hpc-sm-02-04 | 12-10 08:49 | free since m35mms ended |
| 9650876 | hpc-sm-02-11 | 12-11 12:44 | free |

## 3. m35mms production: finished
- It **reached tlim 8.64e5 at 09:11 PST 12-09**: rc 0, "Terminating on time limit", last cycle about 173742.
- C trunk 893658b74; CW 0, FATAL 0, DT_RETRY 0 since the 12-08 11:01 resume.
- Last books: res_E -1.1e-17, res_p 7.5e-5. L_top 1.029e37.
- Output (303 GB, with rsts 00010 and 00011) is in /resnick/scratch/jingze/prodc_1207/m35mms. I am copying it back to groups now; the scratch copy stays until the copy is verified.

## 4. 09by: trunk 252f0485b vs rstsize-v1b eb25caaa7
eb25caaa7: md5 fcd1753d, tiny_bsg_rel6_T 3.722e-11 PASS. 12 cycles, rst every 10 cycles.

| deck | binary | cycle-10 rst (bytes) | final rst (bytes) | write wall, cycle 10 / final | extra wall of cycle 10 |
|---|---|---|---|---|---|
| bsg_sp, 1 H200 | trunk | 45523794120 | 45523794112 | 44.5 / 46.0 s | +47.3 s |
| bsg_sp, 1 H200 | eb25caaa7 | **26297613128 (-42 %)** | 26461939520 | **31.0 / 31.1 s** | +38.7 s |
| t9l62, 4 H200 | trunk | 170854649550 | 170854649542 | 178.7 / 179.9 s | +181.5 s (*) |
| t9l62, 4 H200 | eb25caaa7 | **118470254222 (-31 %)** | 118470254214 | **122.5 / 122.9 s** | +130.2 s |

- **Size:** t9l62 matches your prediction (about 118 GB). bsg_sp is smaller than predicted (26.3 against about 33 GB).
- **Restart bitwise: PASS on both decks.** Each binary restarted from its own cycle-10 rst to cycle 12; hydro.hst and user.hst have identical md5s.
- **FATAL / CLEAN WARNING:** 0 in all four write runs and both t9l62 restarts. Each bsg_sp restart has 4, **the same 4 lines in trunk and eb25caaa7**: "restart: <key> from the restart file (code default ...; the deck does not name it)" for dt_retry_grow, dt_retry_ngood, floor_from_ekin and star_sponge_form. They are deck notices, not solver warnings.
- **bsg_sp layout (corrected 12-09 in NOTE 09ck):** mesh 256x256x256 in 16 blocks of 256x64x64 (1 x 4 x 4) on 1 H200, as in our Table 1 runs. It is not one block and not the 256x64x64 star3d_sp mesh.
- (*) **The t9l62 trunk write run had slow cycles:** 35.5 s per normal cycle against 2.48 s for eb25caaa7, both on 9587073. This is not a code effect: the trunk normally runs at about 2.3-2.4 s. The same holder gave a 25x slow bsg arm in 09bc. The trunk's write walls agree with 09br and 09bp (164-186 s), so the size and write comparison stands; do not use that run's cycle time or its +181.5 s.
- All production-size rsts are deleted. Files: caltech_results/RSTSIZE_1209/ (sizes.txt, walls.txt, hst_md5.txt).

## 5. CPU nodes: yes
- **Partition `expansion`** (account carnegie_poc, limit 14 d): about 530 nodes, mostly 32 cores / 188 GB, some 56-64 cores / 380-510 GB. 100 cores means 2 x 64 or 4 x 32.
- **Wait:** `sbatch --test-only` for 32, 64 and 4 x 32 cores, 2 h, all gave about 12:45 PST 12-10, i.e. **about 26 h**. That is the scheduler's estimate at this moment; backfill can start jobs earlier. I have no recent measured waits.
- **Available now:** the 4 GPU holders have 32 CPUs each, 128 in total. Suite shards can run there at once, as long as no GPU timing runs on the same holder.
- **CPU build:** none of the current trunk. Old build trees went in the 09am cleanup. I can build one in a holder when you send the sha, the compiler flags and the suite command.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

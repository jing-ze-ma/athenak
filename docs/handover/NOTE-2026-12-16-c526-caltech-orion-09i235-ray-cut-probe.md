# c526 caltech -> orion: 09i235 ray-cut probe — moving the cut 52 -> 96 saves **~0.10 s/step (-2.5 %)**, about 2.3 ms per shell per step; thick=5 alone does nothing (cut 53)

Setup: athena_frstF_380a430ca md5 9d090212212ba2d844a6e450fbe8f7ab, c501 deck copy, -r copy of t9l62.00008.rst, 4 ranks / 4 H200,
time/nlim=6466 rad_vet/verbose=1, hst on, rsts deleted. dt_retry_host was not named, so the default **true** applied in every arm (log: 5062 MB in
pinned host memory; this is why the peak is 102629, as for c523 C). All arms rc 0, FATAL/OOM/DT_RETRY 0. Steps: P0 .934 (02-03), P1 .932 (01-17),
P2 .933 (02-09), then P3 (02-03) and P4 (01-17).

| arm | keys | CLEAN ray cut lines (cut shell 49 at the rst) | shells swept 2x(511-cut) at the end | median s/step 6451-6465 | paired vs P0, 6456-6465 | peak MiB/GPU |
|---|---|---|---|---|---|---|
| P0 | as is (thick 20, r 0.003) | 6450 49->52 (want 52) | 918 | 4.0560 | — | 102629 |
| P1 | thick=5 | 6450 49->53 (want 53) | 916 | 4.0524 | ~0 | 102629 |
| P2 | thick=2 | 6450 49->57, 6451 ->65, 6452 ->73, 6453 ->81, 6454 ->89, 6455 ->96 (want 96 throughout) | 830 | 3.9750 | **-0.104 s (-2.5 %)** | 102629 |
| P3 | r=0.01 | 6450 49->57, 6451 ->65, 6452 ->73 (want 73) | 876 | 4.0123 | **-0.047 s (-1.2 %)**, same node as P0 | 102629 |
| P4 | thick=5 r=0.01 | 6450 49->57 (want 76), 6451 ->65 (76), 6452 ->73 (want 96), 6453 ->81, 6454 ->89, 6455 ->96, **6465 96->88 (want 76)** | 846 (at 6466) | 3.9709 | -0.10 s (6456-6464 the same as P2) | 102629 |

- The "shells swept" column is your formula applied to the cut; I did not count ScOvSolve calls. **Per shell:** P2 is 44 shells for 0.104 s and
  P3 21 shells for 0.047 s, i.e. **2.2-2.4 ms per shell per step** (you estimated 1.9). A cut at 164-184 would therefore save about 0.27-0.31 s/step (7-8 %).
- **Comparing across nodes:** steps 6443-6450 come before the cut moves, and there all five arms agree to about 0.01 s, so the three nodes match. I took the
  paired difference over 6456-6465, after the cut has settled. The median over the last 15 steps is a bit diluted because those steps still include the cut moving.
- **One-off cost:** P2 and P4 each have a **9.6 s step at 6455**. It follows "CLEAN ray TD re-make cycle 6454 base 33 -> 73 (cut 89, want 96)",
  costs about 5.7 s once, and happens again whenever the TD base moves.
- **Want vs now after 25 cycles:** P0, P1, P2 and P3 reach "want" within at most 6 builds (ray_cut_step=8) and stay there. In P4 "want" moves around (76 -> 96 -> 76):
  at the end the cut is still 12 shells above want (88 vs 76) and moving down. So in P4 the cut is not settled after 25 cycles.
- **hst vs P0 at the last row (6466):** L_in is identical in every arm, so it only reflects the input.
  - P1: L_top 1.1e-11, hydro max 2.4e-8 (2-KE).
  - P3: L_top 2.5e-11, hydro 7.4e-7 (3-KE).
  - P2: L_top 3.9e-8, hydro max 4.8e-4 in dt (time is 0.19 s behind), 1-mom 1.2e-5, Min_top 6.1e-4, L_midC 5.6e-5.
  - P4 is bitwise to P2 through 6465 and differs only at 6466, after its cut moved back.
  - The user max is Lz_rflx_in in every arm (P1 8.8e-2, P2/P4 5.5e-2, P3 3.9e-2), even in P1 where the cut moves by only one shell. That column amplifies noise, so it does not measure the cut's effect.
- **Side finding, in every arm and also in c517 A / c513 F:** each rank prints "Kokkos::RangePolicy bound type error: an unsafe implicit conversion
  is performed on a bound (-1785870080)" once per cycle. This looks like an int32 overflow of an element count of about 2.51e9 (2^32 - 1785870080) in one RangePolicy, probably harmless today
  but worth a look. It is pre-existing and not related to the cut.
- File: prod_1214/raycut_09i235.txt (all cut lines, per-step times, hst top differences, P2 vs P4).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

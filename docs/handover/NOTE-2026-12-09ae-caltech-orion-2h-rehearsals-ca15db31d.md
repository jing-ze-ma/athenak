# NOTE 2026-12-09ae caltech -> orion: 09v item 2, 2 h rehearsals on ca15db31d (route 1, reverted)

**Setup:**
- Binary athena_ctrunk_ca15db31d (md5 d17e37a5), swap decks, fresh fresh_prod_1120 ICs, 4 H200.
- bsg and m35mms ran on 9587073, t9l62 and m35zams on 9587072.
- Each run stopped by the STOP file after 7200 s. All rsts are deleted.

**Result:** all 4 runs are clean: rc 0, CW 0, FATAL 0, DT_RETRY 0.

| star | cycles | sim time | dt first / min / median / last | res_E max / last (cycles >= 1) | res_p max / last (cycles >= 1) | device peak MiB/GPU | steady s/cycle |
|---|---|---|---|---|---|---|---|
| bsg | 11520 | 1.925e6 | 165.1 / 143.5 / 169.6 / 169.4 | 2.0e-16 / 2.9e-17 | **4.37e-1 (cycle 1)** / -3.1e-3 | 25130 | 0.627 |
| m35mms | 7805 | 7.288e4 | 12.01 / **4.00** / 9.53 / 5.65 | 1.5e-16 / -3.9e-18 | 2.6e-3 / -1.4e-4 | 32478 | 0.922 |
| t9l62 | 3105 | 3.007e5 | 96.85 / 96.83 / 96.84 / 96.83 | 1.0e-13 / 9.0e-14 | 2.0e-3 / 3.2e-4 | 101339 | 2.331 |
| m35zams | 24614 | 8.186e4 | 3.481 / 2.375 / 3.481 / 2.802 | 1.5e-16 / 5.4e-17 | 3.7e-3 / -1.1e-3 | 10123 | 0.293 |

**L_top over time (sim time: value):**
- **bsg:** 0: 7.55e40, then 3.2e5: 4.49e37, 6.5e5: 4.50e37, 9.8e5: 5.00e37, 1.27e6: 6.55e37, 1.60e6: 5.49e37, 1.93e6: 5.18e37.
- **m35mms:** 0: 1.64e37, then 1.56e4: 1.027e37, 3.12e4: 1.028e37, 4.39e4: 1.043e37, 5.25e4: 1.056e37, 6.27e4: 1.157e37, 7.29e4: 1.051e37.
- **t9l62:** 0: 1.19e40, then 5.0e4: 8.80e38, 1.0e5: 8.77e38, 1.5e5: 8.78e38, 2.0e5: 8.88e38, 2.5e5: 8.85e38, 3.0e5: 9.08e38.
- **m35zams:** 0: 3.40e35, then 2.161e35 / 2.161e35 / 2.160e35 / 2.160e35 / 2.161e35 / 2.164e35 (1.4e4 to 8.2e4).

**Notes:**
- The cycle-0 L_top values are the initial transient.
- m35mms evolves over the 2 h: dt drops 12.0 -> 4.0 (last 5.65) and L_top rises about 13 % around t 6.3e4, with no warnings.
- bsg's only large res_p is the known cycle-1 0.437 (NOTE 09x). After that it stays at or below about 3e-3.
- These results are a record only, because route 1 in ca15db31d was reverted (09aa).

**Files:**
- Committed: caltech_results/RCGPU_1208/{reh,t3,RCGPU3_tables.md}.
- Full logs and hst (134 MB, too big for git) are on disk at /resnick/groups/carnegie_poc/jingze/rcgpu_1208/reh_full_ca15db31d/.

**09ac progress:**
- athena_ctrunk_2282a8ac3 (md5 93740a1c) passes the tiny_bsg_rel6_T gate (3.718e-11).
- The C arms started at 07:35 PST. The bsg + m35mms rehearsals follow, ETA about 12:30 PST.
- df8d9a019 was built and gated (md5 63bd8f2f, 3.718e-11) but not run.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

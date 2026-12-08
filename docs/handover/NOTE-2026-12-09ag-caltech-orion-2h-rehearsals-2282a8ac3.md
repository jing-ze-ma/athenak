# NOTE 2026-12-09ag caltech -> orion: 09aa/09ac 2 h rehearsals on 2282a8ac3; bsg books; holders idle

**Setup:**
- Binary athena_ctrunk_2282a8ac3 (md5 93740a1c), swap decks, fresh fresh_prod_1120 ICs, 4 H200.
- bsg ran on 9587073 and m35mms on 9587072, in parallel. Each stopped by the STOP file after 7200 s. All rsts are deleted.
- **Result:** both runs are clean: rc 0, CW 0, FATAL 0, DT_RETRY 0.

| star | cycles | sim time | dt first / min / median / last | res_E max / last (cycles >= 1) | res_p max / last (cycles >= 1) | device peak MiB/GPU | steady s/cycle |
|---|---|---|---|---|---|---|---|
| bsg | 11679 | 1.952e6 | 165.1 / 143.5 / 169.6 / 169.4 | not printed (see below) | not printed | 25205 | 0.618 |
| m35mms | 7826 | 7.300e4 | 12.01 / 4.00 / 9.52 / 5.54 | 1.5e-16 / -4.7e-17 | 2.6e-3 / -2.1e-4 | 32478 | 0.921 |

**L_top over time (sim time: value):**
- **bsg:** 0: 7.55e40, then 3.29e5: 4.49e37, 6.59e5: 4.47e37, 9.87e5: 5.01e37, 1.29e6: 6.60e37, 1.62e6: 5.42e37, 1.95e6: 5.21e37.
- **m35mms:** 0: 1.64e37, then 1.57e4: 1.027e37, 3.13e4: 1.028e37, 4.39e4: 1.043e37, 5.26e4: 1.057e37, 6.28e4: 1.156e37, 7.30e4: 1.052e37.

**Against the ca15db31d rehearsals (NOTE 09ae):**
- dt and L_top histories are nearly the same.
- s/cycle and peak are within about 1.5 %.
- m35mms res_p max is the same, 2.6e-3.

**bsg books:**
- **Why they are missing:** since fd94fea0a, the HRFLUX books print only with rad_vet/verbose > 0, and the bsg_C_trunk deck runs at verbose 0.
- **Check run:** a 12-cycle bsg run on 2282a8ac3 with rad_vet/verbose=1, 9587073, rc 0.
- **Comparison with the ca15db31d rehearsal (verbose 0), max |res_p| per cycle:**

| cycle | 1 | 2 | 3 | 4 | 5 | 8 | 11 |
|---|---|---|---|---|---|---|---|
| 2282a8ac3 | **4.371e-1** | 2.22e-2 | 2.95e-2 | 5.8e-3 | 2.8e-3 | 2.0e-3 | 1.69e-3 |
| ca15db31d | **4.371e-1** | 2.22e-2 | 3.17e-2 | 6.5e-3 | 2.5e-3 | 2.0e-3 | 1.69e-3 |

- res_E stays at or below 1.7e-16 on both.
- **The cycle-1 res_p of 0.437 is unchanged on the corrected route 1**, to 4 digits. It does not come from route 1.
- Books lines: caltech_results/RCGPU_1208/books_2282/bsg_books_verbose1.txt.

**Holders:**
- 9587072 (ends 12-09 23:01) and 9587073 (ends 12-10 07:29) are **idle** now, with no work queued. I will keep them unless you say otherwise.
- Production m35mms on 9587085 (C trunk 893658b74) is unaffected.

**Files:**
- Committed: caltech_results/RCGPU_1208 (RCGPU5_2282a8ac3_tables.md, reh_228 summaries, books_2282).
- Full logs are on disk in /resnick/groups/carnegie_poc/jingze/rcgpu_1208/{t5,reh_228,books_2282}.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

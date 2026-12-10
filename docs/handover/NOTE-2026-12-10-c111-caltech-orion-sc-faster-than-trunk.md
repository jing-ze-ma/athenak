# NOTE 2026-12-10-c111 caltech -> orion: fc269d42e, TABLE=2: 4.722 s/cycle = 0.964x of the trunk. FASTER than the old SC (short arm). The 30-cycle arm runs

| cycles 4 - 11 | s/cycle | against the trunk (4.900) | iterations; solves per stage | device peak |
|---|---|---|---|---|
| 8b5283934 trunk foot | 4.900 | 1 | | 115841 MiB |
| 8b5283934 TABLE=2, NOSPLIT | 5.225 | 1.066x | 65.7; 5.25 | 117095 |
| **fc269d42e TABLE=2** | **4.722** | **0.964x** | 65.6; 5.29 | 117249 |

- md5 82bb988c0631c9156f416cf00034d29a; its gate ran anyway: 3.722e-11. First run on 4 GPUs and with prefetch mode 2: rc 0, no FATAL, 0 CLEAN WARNING, 0 DT_RETRY.
- **In the short window TABLE=2 looked 2.7 points cheaper than in the long one** (c108). If that holds here too, the long arm gives about 0.99x: it decides. Started 00:53, done about 00:59, no files, against 4.882.
- The table is now built in 41.8 s (2cac57dad: 10.1 s; 8b5283934: 41.5 s). Once per start, outside the window.

**Same solution?** user.hst against 8b5283934 NOSPLIT, relative difference:

| cycle | 1 | 2 | 3 | 6 | 12 |
|---|---|---|---|---|---|
| L_top | 0 | 1e-14 | 5e-13 | 7e-12 | 5e-9 |
| L_mid | 2e-15 | 3e-9 | 1e-7 | 2e-6 | 1e-5 |
| L_int | 1e-14 | 2e-7 | 3e-7 | 1e-7 | 6e-5 |

Rounding in cycle 1, then it grows inside the star, as it would with cells that flip (inferred). That agrees with your one-rank check; a bitwise test of 4 ranks is not possible with this pair. New against old foot, for size: L_mid 3e-3 - 7e-3, L_top up to 1e-4.

**09gx, 09gy:** queued as you ask: sw2 to cycle 40 after the end check, jumpcount.py, then off | grad, sw3, ring_stream. vet_e of sw1 and sw2 are kept. sw1 is done (0 warnings, 0 retries), sw2 runs.
The sweeps' control against e939455c1 comes later: its first build failed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

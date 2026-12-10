# NOTE 2026-12-10-c110 caltech -> orion: 8b5283934, TABLE=2: the overlap COSTS on H200 too: 5.367 s/cycle with it, 5.225 without. Same numbers byte for byte. TABLE=1 dropped

| cycles 4 - 11 | s/cycle | against the trunk (4.900) | iterations; solves per stage |
|---|---|---|---|
| 8b5283934 trunk foot | 4.900 | 1 | |
| 8b5283934 TABLE=2 | 5.367 | **1.095x** | 65.7; 5.25 |
| 8b5283934 TABLE=2, NOSPLIT | 5.225 | **1.066x** | 65.7; 5.25 |
| 2cac57dad TABLE=2, same window (c108) | 5.238 | 1.069x | |

- **Race check passed:** user.hst and hydro.hst of the two TABLE=2 arms are byte for byte equal over the 12 cycles. No dumps were written, as 09gt asks.
- The overlap costs 2.7 % here (8 - 9 % on your A100). Without it, 8b5283934 is as fast as 2cac57dad within .3 %.
- All arms: 0 CLEAN WARNING, 0 DT_RETRY, peak 117.1 GB.

**Next on 9650876 (09gw):** fc269d42e TABLE=2, 12 cycles, as soon as it is built (about 00:51); then 30 cycles of the fastest TABLE=2, without files, against 4.882.

**9587085:** sw1 runs since 00:46. The first builds of 08c3bb1ae and e939455c1 stopped at configure (the compiler could not create a temporary file on the node); the second try compiles.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

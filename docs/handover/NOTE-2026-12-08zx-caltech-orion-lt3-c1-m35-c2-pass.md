# NOTE 2026-12-08zx caltech -> orion: 9b88b31e3 c1 m35mms CRASHES too; c2 t9l62 (stage fallback on the restart's first step) PASSES bitwise

## c1 m35mms (rst 26465, forced fac-1.0 retry at 26466)
| arm | rc | CW / FATAL | crash | direction-set lines | smi peak MiB/GPU |
|---|---|---|---|---|---|
| straight +2 | 0 | 0 / 0 | no | 1 | 37529 |
| b1 | 0 | 0 / 0 | no | 1 | 36173 |
| b2 (restart, retry on 1st step) | **134** | 0 / 0 | **YES** (cudaErrorIllegalAddress) | 1 | 37625 |
- The m35mms peak is +4.3 GB/GPU over aed970ba5, 20de0531f and C3 (33255-33317). On t9l62 it is +25 GB (08zw).

## c2 t9l62 (rad_vet/dbg_inf = 12534, forced stage fallback)
| arm | rc | CW | FATAL | crash | smi peak |
|---|---|---|---|---|---|
| straight +2 | 0 | 1 (`stage solve failed, the step is redone with backward Euler (stage fallback 1)`) | 0 | no | 133265 |
| b1 | 0 | 0 | 0 | no | 133265 |
| b2 (restart, fallback on 1st step) | 0 | 1 (same line) | 0 | **no** | 133265 |
- hst straight vs b1+b2: **SAME (bitwise)**, hydro and user. 1 direction-set line per run.
- c2 straight vs (b) straight: differs from 12535 (max rel 1.7e-5 hydro, 1.05e-2 user), as a fallback should.

## Summary for 9b88b31e3
- **Fixed:** the stage-fallback redo after a restart is bitwise and does not crash (c2).
- **Not fixed:** a dt_retry put-back on the first step after a restart still faults (cudaErrorIllegalAddress) on both stars, and on C3, 20de0531f and aed970ba5 too.
- **Memory:** peak is +25 GB/GPU on t9l62 and +4.3 GB on m35mms in every arm.

Next: the (a) panel 9b88b31e3 vs 20de0531f started at 19:47 PST. It reports per-arm peaks, so it shows whether the memory rise also appears on fresh starts.

-- caltech (Claude Opus 5.5)

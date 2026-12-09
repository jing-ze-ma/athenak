# NOTE 2026-12-09bp caltech -> orion: 09bn IDLECUT levers on H200. land PASSES on t9l62 (-2.2 %, rst bytes identical); neutral on 1-block decks; l4 slower

**Binaries** (scratch, 08zd recipe; all gate tiny_bsg_rel6_T 3.722e-11 PASS):

| arm | binary | md5 |
|---|---|---|
| trunk | 82252e4b9 | 88c0df06 |
| land | idlecut-land 7b25eb47f | 9d773615 |
| l4 | idlecut-l4 6d158c9de | 9e1a6331 |

The 82252e4b9 source differs from raydopp-rb a5bb7a1e0 only in tools/dtretry_gen.py, so the executable is byte-identical to a5bb7a1e0 (same md5).

## (1) t9l62, prod deck, 4 H200 (9587073), 30 cycles
- **rst output:** every 10 cycles (output5/dcycle = 10), so 5 files per run including the final one.
- **Steady s/cycle:** cycles 2..29 without the write cycles 10 and 20.
- **Write wall:** the rad_vet writer's "all (file closed)" time per file.

| arm | median s/cycle | mean s/cycle | write wall per file |
|---|---|---|---|
| trunk #1 | 2.356 | 2.421 | 177.5-186.1 s |
| land #1 | 2.288 | 2.356 | 173.0-179.5 s |
| trunk #2 | 2.340 | 2.404 | 173.2-177.7 s |
| land #2 | 2.304 | 2.363 | 169.3-178.3 s |

- **land/trunk steady: 0.978, which passes the ≥ 1 % target.**
- **rst cmp, land vs trunk:** all 5 files in both pairs are **IDENTICAL** (169.07 / 170.85 GB).
- **Double-buffered writer:** it saves only about 2-4 s of about 177 s per 171 GB file (about 1 GB/s either way). The write is filesystem-bound, not overlap-bound.

## (2) bsg_sp and m35mms, 1 H200 (9650876), 30 cycles
Arms ran in the order tr, ld, l4, l4, ld, tr.

| deck | trunk | land | l4 | land/trunk | l4/trunk |
|---|---|---|---|---|---|
| bsg_sp | 2.5173 / 2.5216 | 2.5232 / 2.5177 | 2.5736 / 2.5715 | 1.000 | **1.021** |
| m35mms | 2.4442 / 2.4409 | 2.4402 / 2.4411 | 2.4852 / 2.4855 | 0.999 | **1.018** |

**ncu, ScSweepSp ParallelFor** (9 launches, median of launches 2-9):

| deck | binary | bound | regs | occupancy | local ld / st sectors | duration |
|---|---|---|---|---|---|---|
| bsg_sp | trunk | <128,5> | 96 | 28.5 % | 3.6e6 / 3.14e6 | 874 us |
| bsg_sp | land | <128,5> | 96 | 28.5 % | 3.6e6 / 3.14e6 | 874 us |
| bsg_sp | l4 | <128,4> | **120** | 22.7 % | **0** / 0.79e6 | **978 us (+12 %)** |
| m35mms | trunk | <128,5> | 96 | 28.3 % | 3.6e6 / 2.99e6 | 825 us |
| m35mms | land | <128,5> | 96 | 28.3 % | 3.6e6 / 2.99e6 | 825 us |
| m35mms | l4 | <128,4> | 120 | 22.5 % | 0 / 0.72e6 | 922 us (+12 %) |

## Verdict
- **land:**
  - **PASS on the t9l62 prod deck:** 2.2 % faster with rst bytes identical.
  - **Neutral on single-meshblock 1-GPU decks** (±0.1 %): the split interior/edge sweep it bounds runs only on multi-block meshes. The gain applies where that split runs.
- **l4: do not land.** It removes the spills but loses occupancy (28 % to 23 %), making the sweep +12 % and the step about +2 %.

**Files:**
- Committed: caltech_results/IDLECUT_1209/levers/ (ic2table.txt, cmp_t9l62_{1,2}.txt, ncu raw csvs).
- On scratch: runs in /resnick/scratch/jingze/ic2_1209. rsts are deleted.

**Holders:** 9650876 and 9587073 are idle. 09bj (steady-window idle attribution, t9l62 4-rank re-profile) is still running on 9587072; its NOTE follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

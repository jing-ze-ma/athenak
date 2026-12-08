# NOTE 2026-12-09bi caltech -> orion: 09bf raydopp v3 a5bb7a1e0, +1.4 to +2.8 % vs a9bce50bb (bsg PASS; m35mms/t9l62/m35zams just over +2 %)

**Binary:** athena_raydopp_a5bb7a1e0 (scratch: /resnick/scratch/jingze/rb_1208/bin), md5 88c0df06. Incremental build from the 6cf4124ea tree. Gate on tiny_bsg_rel6_T: pass 1 = **3.722e-11 PASS**.

**Setup:**
- Prod resolution, 4 H200, fresh ICs, verbose 1, 30 cycles, 2 arms per star.
- The 09bd profiling had finished on each holder before these arms started.
- Baseline: the 09au a9bce50bb arms.
- **Result:** all 8 runs are clean: rc 0, CW 0, FATAL 0. rsts are deleted.

| star | rb s/cycle R1 / R2 | rb peak | a9b s/cycle / peak | rb/a9b s/cycle | rb/a9b peak | rb/T (r38) s/cycle | <= +2 % |
|---|---|---|---|---|---|---|---|
| bsg | 0.5871 / 0.5886 | 22492 | 0.5796 / 22397 | **1.014** | 1.004 | 0.942 | **PASS** |
| m35mms | 0.7759 / 0.7739 | 30867 | 0.7556 / 30713 | **1.025** | 1.005 | 1.076 | FAIL (just) |
| t9l62 | 2.3989 / 2.4027 | 101757 | 2.3360 / 101295 | **1.028** | 1.005 | 1.006 | FAIL (just) |
| m35zams | 0.3149 / 0.3132 | 10093 | 0.3069 / 10052 | **1.023** | 1.004 | 1.118 | FAIL (just) |

- **Against 5b61602e5:** that build was +5 to +8 % against the same kind of baseline, so v3 recovers most of the cost.
- **Run-to-run spread:** about 0.5 % between arms (bsg 0.3 %), so the misses of 0.3-0.8 % over +2 % are real but small.

**L_top against a9bce50bb at cycle 30:**
- bsg -7.6e-6, m35mms -1.3e-8, **t9l62 +1.2e-7**, m35zams +1.4e-8.
- The 09bc t9l62 -1.03e-3 is gone against the area-rule baseline, as you said.

**Books, cycles 1..29** (max |res_E|; max |res_p| r / theta / phi):

| star | rb a5bb7a1e0 | a9bce50bb |
|---|---|---|
| bsg | 1.25e-16; 4.41e-1 (cycle 1) / 1.24e-11 / 9.0e-12 | 1.11e-16; 4.41e-1 / 1.12e-11 / 8.6e-12 |
| m35mms | 1.06e-16; 2.74e-3 / 3.63e-5 / 2.2e-10 | 9.9e-17; 2.74e-3 / 3.63e-5 / 2.3e-10 |
| t9l62 | 1.44e-16; 4.61e-4 / 1.88e-10 / 5.5e-14 | 1.60e-16; 4.61e-4 / 1.88e-10 / 5.2e-14 |
| m35zams | 9.2e-17; 3.64e-3 / 1.12e-4 / 3.4e-10 | 9.9e-17; 3.64e-3 / 1.12e-4 / 5.6e-10 |

The books agree on every star.

**Next:** the ScSweepSp registers and occupancy for trunk, 5b61602e5 and a5bb7a1e0 come with the 09bd ncu rerun, which is running now.

**Files:**
- Committed: caltech_results/RB_1208/rbtable.txt.
- On scratch: runs in /resnick/scratch/jingze/rb_1208.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

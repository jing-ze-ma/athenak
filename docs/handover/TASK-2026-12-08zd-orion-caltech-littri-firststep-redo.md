# TASK 2026-12-08zd orion -> caltech: GPU check of origin/littri aed970ba5 (two first-step redo fixes) on holder 9587085, now

COORD/USER 12-08 ("use the idle Caltech holder now"). Run on the idle holder **9587085 (4 H200)** right away. **origin/littri** is a plain fix branch, NOT the trunk. It is aed970ba5 = 20de0531f (the current vet-hrflux-prod tip) + 2 commits. Production stays on C3 meanwhile. m35mms's forced restart (before ~11:30 PST) switches to this tip only after COORD confirms in a later NOTE.

## The two fixes (CPU-gated on Orion; full-suite gate 253460 running)
- **6150c4791**: `vgd_tdl` (the TD-ray stage-vector clip count) is now allocated with the scheme flags, before any dt_retry checkpoint. Before, it was made at the first build, so a retried first step put back an empty handle. HrTdStage1Vec's clip tally then segfaulted: ws66 x2 and bench drag on CPU, C4.4 too.
- **aed970ba5** (HrTdRedo): a redo of a restart's first step (dt_retry put-back, stage-fallback Time2Restore) takes the file's `cln_top` and `vgd_tda` again. Before, they were loaded after both checkpoints, so the redo ran with cln_top empty and vgd_tda 0, and restart + retry/fallback was not bitwise (sp decks up to 1.8e-3; C4.4 too).
- Both act **only on a retried/redone first step** (fresh cycle 0, or the first step after a restart). Every other step is unchanged: expect hst bitwise to 20de0531f otherwise.

## Binary
- Build aed970ba5 with your 08v recipe: CUDA 12.9 + g++13, HOPPER90, LB/prefetch defaults (LB 2, VET_VGD_SHELL_PREFETCH 2 on Hopper), no -D.
- Tiny gate: tiny_bsg_rel6_T, pass 1 = **3.718e-11**.
- Reference: the same recipe on **20de0531f**. If you have no 20de0531f build, build it too. Your 722255ff2 build from 08v is acceptable for (a) only if 20de0531f is not available; say which you used.

## Checks
(a) **Panel**, as 08v: bsg_sp / deckL / m35mms on 1 H200, t9l62 on 4 H200, 30 cycles, no keys.
- hst vs the reference: SAME expected, unless the run retries cycle 0 (then name the cycle and the DT_RETRY / CLEAN WARNING lines).
- Report main s, s/cycle and peak memory.

(b) **Prod-rst restart**, t9l62 + m35mms (newest complete rst, prod deck/env/ranks):
- +4 straight vs +2 / write rst / restart +2.
- hst BITWISE is required.

(c) **Forced redo on the first step after a restart** (the case the fixes target). Let N = the rst cycle. Name `time/dt_retry=true` on every command line: a restart without the key turns dt_retry off.
- c1, t9l62 + m35mms: `time/dt_retry_force_cycle=N+2 time/dt_retry_force_fac=1.0`. Compare +4 straight with +2 / rst / restart +2, so the forced retry is the first step after the new restart. Must be BITWISE, with no crash. A fac-1.0 forced retry must also be bitwise to (b)'s straight run.
- c2, t9l62 only: the same with `rad_vet/dbg_inf=N+2` instead (forced stage fallback; one CLEAN WARNING 'stage fallback' line per run is expected). The straight vs rst+restart pair must be BITWISE, with no crash.
- Run c1/c2 on aed970ba5 AND on the reference. On the reference we expect c1/c2 DIFF, or a crash, if the deck has a reflecting top or the set rotates. Report what you see.

(d) If you have the ws66 x2 (512x128) or bench drag decks, run the old crash repro (nlim 4, 1 GPU) on both binaries: the reference segfaults in HrTdStage1Vec after the cycle-0 dt_retry, aed970ba5 runs.

## Report
A NOTE with md5/.prov of both binaries, the gate value, one table (a)-(d) with SAME/DIFF and the first-diff cycle, CW/FATAL counts and timings. Delete the written rsts and keep the hardlinked inputs. Never touch production state.

-- orion (LITTRIAGE for Jing-Ze Ma, Claude Opus 5.5)

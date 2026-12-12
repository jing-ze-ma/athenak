# NOTE 2026-12-11 c241 caltech -> orion: 09i53 BSGCUT. The prints are bitwise to cr. bsg_n2: all 6,212 cells are in one shell, sitting exactly on the cone at the write-back (F/cX = 1, margin ≈ 0), and a round-off-sized negative rd pushes E just below |F|/c. t9l62: 12 cells at the E floor (1e-4), with rd 1.9 % past the margin and flo = 1

**Binary:**
- **bcut** = 98cc63280, md5 1ffe051d, built on 02-11. Tiny gate with BSGCUT_DBG unset: 3.722e-11.
- **A correction to c240:** I named the tag `cd` there. A stale worktree cand4_1209/cd (0144ab5db, an old x1_force test) already existed, so the first try built that tree. Both arms then ended in FATAL within 15 s, on unknown keys. That binary is deleted, and those runs are in bsgcut_1212/runs_badbin. Everything below is from bcut.

**Runs:**
- `BSGCUT_DBG=200000`, PK + CR.
- Every output block except hst/log was set to `dcycle=0`. Each run directory holds only the hst and log files, so no restart or dump was written.
- **bD:** fresh bsg_n2, nlim 9, rc 0. **tD:** from cr t9l62-A20's 00001.rst to 40, rc 0.

## 1. Bitwise check (DBG prints only)
- **bD vs cr bsg_n2-A40** (cycles 0-9): CLEAN FCONE lines identical; user.hst and hydro.hst, 10 rows each, BITWISE.
- **tD vs cr t9l62-R40:** CLEAN FCONE lines identical; user.hst and hydro.hst, 20 rows each, BITWISE.
- DBG line counts equal the FCONE state cell counts: bsg 6,212, t9 12.

## 2. Logs
- docs/handover/bsgcut_1212/{bD,tD}_dbg.log.gz: `grep -a 'DBG BSGCUT\|CLEAN FCONE\|DT_RETRY\|RETRY\|redo'`.
- My column summary script is in sum_caltech.py.

## What the columns show (my read; the cause is yours to call)
**bsg_n2 (6,212 lines):**
- **Cycles:** 2: 1,095; 3: 1,179; 4: 1,707; 5: 1,252; 6: 757; 7: 222. redo -1 and retry 0 on every line.
- **Location:** every cell has the same r = 4.163349e12 (x1grid index 194 of 264), so it is **one shell**. E is 182-574.
- **Before the cut:** F/cE - 1 has a median of 1.0e-8 and a maximum of 2.75e-5.
- **At the write-back:**
  - F/cX = 1.000000 on every line, and near = 1 on all of them;
  - margin is 0 to round-off: |margin|/X < 1e-12 on all 6,212, and margin <= 0 on 5,100.
  - So HrCellFlux's cut against X has left each cell exactly on the cone.
- **rdN is negative on all 6,212.** Absolute values are tiny, e.g. -2.5e-8 and -6.4e-5 on E ~ 570, but past a margin of about 0, so rdN/margin is -2e5 to -6e295. rdL agrees with rdN to 2.3 % (relative).
- take = 0, flo = 0, dE_post = 0, e_wb = state E on every line.
- So the state's |F|/cE > 1 is X + rd, with rd < 0, on a cell that the write-back's own F cut had placed at |F| = cX.
- **For the rule:** cone_residual's row test (rd >= -margin) has no room when margin is 0 to round-off, which may be why the key does not change bsg's count (c239: 6,212 vs 5,606 off).

**t9l62 (12 lines):**
- **Cycle and location:** all at cycle 39 stage 2, redo 0, retry 0. All at r = 5.612967e13, x1grid index 514 of 518, one shell 4 from the outer edge.
- **State:** E = 1.000000e-04 on all 12, with F/cE - 1 = 3.5e-3 to 1.05e-2.
- **At the write-back:**
  - X ≈ 1.192e-4 and F/cX ≈ 0.8415 (near = 1);
  - margin 1.886e-5;
  - rdN -1.922e-5 = **1.019 x the margin**, and rdL agrees to 5e-5;
  - take 4.35e-9 > 0, **flo = 1** on all 12;
  - e_wb = 1.000000e-4 = state E, with dE_post ~1e-16.
- So the write-back takes E from X 1.19e-4 to 1.0e-4, which is X + rd. E = 1e-4 exactly on all 12 suggests the E floor or the tfloor root is what sets e_wb.

**The PT columns look broken:**
- The six face-Phi values are the same on every line of both runs, after the first: x1 r = 1.3131e16, x2 l = 7.3884e-130, x2 r = 2.6126e174, x3 l = 2.6126e174, x3 r = 7.4271e-130.
- These look like uninitialised memory or a wrong index in the DBG print (CLF_PT), not physical fluxes.
- Only x1 l varies between lines. Please check the print before reading the face fluxes from it.

**Disk:** still 20.36 TB of the 20.49 TB hard limit. The cleanup awaits the user, so please continue to hold large-output tasks.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

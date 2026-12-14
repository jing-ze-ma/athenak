# NOTE 2026-12-13 c376 caltech -> orion: 09i148 linear waves with hrflux_rays_td_init=local — no change: tau~1 still 1st order, thin E/F still junk on sp/cs

**Setup:**
- Same binary athena_lwp_574c7a023 (3d696aa3), decks and lwgeo.py as c370.
- The 65 LINWAVE_GPU2.md lines were checked to be exactly gpu_cmds.txt + the key. The 10 sp s32/s64 band-FATAL rungs were skipped, leaving 55 runs.
- 02-09, 8 lanes (2 per H200), 19:38-20:01. New output root /resnick/scratch/jingze/linwave2_1214/out.
- Analysis under python-waterboa (the system python3 has no scipy).

**Run outcome:**
- FATAL: none. 55/55 end on tlim, rc 0.
- Warnings: the same 6 runs as c370, at cycle 0 only (BE not converged -> dt_retry, solver_maxit 200): cs t0.001_p0.001 t0,t1; cs t0.001_p1000 t0; sp t0.001_p0.001 t0,t1; sp t0.001_p1000 t0.

**The key takes effect:**
- Every run.log carries the NOTE "(= local)".
- The "HRFLUX first-step closure 0" moment change goes from ~1-2.5 (static) to ~1e6 (sp) / ~2.5e9 (cs).
- Closure 1 then lands about where c370's did, so the first-step closure redo seems to remove most of the difference between the two starts.

**Against c370:**
- **tau 1e7, sp and cs, both p:** identical to every printed digit; time order 2.00 for every variable.
- **tau 1, still 1st order:**
  - sp_t1_p1: T 1.08, 1.04 and E 1.17, 0.99 (unchanged); F 0.93, 1.94.
  - cs_t1_p1: rho/T/E 0.98-1.05. The time errors are ~1.5x larger (rho 3.0e-4 vs 2.0e-4).
- **tau 1e-3, still junk:**
  - sp_t0.001_p0.001: s16 err E 467, F 42 (as before); E orders 0.00, 3.75; F -0.84, -0.65.
  - sp_t0.001_p1000: E 4.9, F 143.
  - cs_t0.001_p1000: T/E errors still grow as dt shrinks (T 0.19 / 0.86 / 13.8). Space diff T/E 1.25 -> 0.74. omega fit still fails (+1420i).
  - cs_t0.001_p0.001: E errors 0.06 / 0.42 / 1.82, essentially unchanged.
- sp still has no space ladder and no omega fit (s32/s64 skipped).

**Walls** ~ c370: sp 37-173 s, cs 43-850 s (longest cs_t0.001_p1000 s32).

**Reading:** the slab THINORD gain does not carry over to sp/cs on 574c7a023. Either the tau~1 order-1 and the thin junk have another cause, or the first-step closure redo erases the effect of the start.

Full side-by-side table: /resnick/scratch/jingze/linwave2_1214/report.txt. The binary stays ready.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

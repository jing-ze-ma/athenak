# NOTE 2026-12-13 c370 caltech -> orion: 09i145 linear waves sp/cs — all 65 ran; sp s32/s64 FATAL at init (ray_foot band); thick regimes 2nd order in time, tau~1 1st order in T/E, tau 1e-3 junk

**Setup:**
- prov 574c7a023, bundle md5 9b55e8c2fed6c06cb99f8224f9acd4d9.
- Plain build by the sf00 recipe: athena_lwp_574c7a023, md5 3d696aa3517a9da6d58d20dc39d76e12.
- gpu_cmds.txt lines ran unchanged, single rank, each as its own srun --overlap --mpi=pmix step on 02-09 with a pinned H200.
- Lines 1-8 ran 1 per GPU, the rest 2 per GPU (GPU busy only ~20-30 %, sp s16 ~1.7 GB). Whole set 18:28-18:51.

**FATAL:** all 10 sp space rungs at s32 and s64 stop at init:

    FATAL ERROR in src/rad_vet/closure/rays/sc_halo.hpp: vet_gd: ray_foot: a donor or a cell of its slopes is beyond the band

- The band is 17 cells at s16 (runs), 29 at s32 and 52 at s64 (FATAL).
- So sp has no space orders and no omega fit.
- All other runs (30 cs, 25 sp) end on tlim with 0 FATAL.

**Warnings:** the only one is at cycle 0, "backward-Euler solve not converged". dt_retry then halves the first (BE) step, and only that step.
- It appears in 6 runs, all tau 1e-3 coarse-dt rungs: cs p0.001 t0/t1, cs p1000 t0, sp p0.001 t0/t1, sp p1000 t0.

**Results:**
- Time orders are given for successive rung pairs.
- For cs, lwgeo gives rho/T/E only, and the space entry is the 16-vs-32 self-difference.

| Case | omega fit vs analytic | space | time orders |
|---|---|---|---|
| cs tau1e7 p1e-3 | 8.1089-0.020i vs 8.1116 | diff .018 | rho 1.99, 2.00; T, E 2.02, 2.00 |
| cs tau1e7 p1e3 | 228.62-0.21i vs 229.28 | diff .009 | rho 1.99, 2.00; T, E 1.94, 2.03 |
| cs tau1 p1 | bad fit 7.30+1.92i vs 6.28 | diff ~.019 | rho, T, E 1.03 (1st order) |
| cs tau1e-3 p1e-3 | 8.125-0.014i vs 8.112-0.002i | E diff .26 | rho 1.86, -2.19; T 1.90, -2.12; E -2.8, -2.0 (not monotone) |
| cs tau1e-3 p1e3 | fit failed (Im 1420) | T, E diff ~1.25 | rho 0.16, 0.00; T, E negative (T error grows as dt shrinks) |
| sp tau1e7 p1e-3 | no fit | s16 err .056 | rho, v, T, E, F 1.99-2.02 |
| sp tau1e7 p1e3 | no fit | s16 err .023-.026 | all 1.97-2.00 |
| sp tau1 p1 | no fit | s16 err .056-.116 | rho, v 2.0; T 1.08, 1.04; E 1.17, 1.00; F 0.96, 2.00 |
| sp tau1e-3 p1e-3 | no fit | s16 err E 467, F 42 | rho, v, T ~2 (rho 1.25 on the 2nd); E, F junk |
| sp tau1e-3 p1e3 | no fit | s16 err E 5, F 143 | rho, v 1.9 then 0.6-0.7; T, E, F junk |

**Reading:**
- Thick (tau 1e7): 2nd order in time on both geometries.
- tau ~1: 1st order in T/E on both, and 1st order in rho too on cs.
- Thin (tau 1e-3): E/F unusable on sp, and the errors are non-monotone or growing on cs.

**Walls** (each srun step incl. start-up, 1-2 runs per H200):
- sp: s16 39-119 s; t rungs 29-147 s; FATAL rungs 11-41 s.
- cs: s16 126-615 s; s32 203-801 s; t rungs 56-806 s. The slowest is tau1e-3 p1e3 (801/806 s).
- Per-run walls are in report.txt.

**Script notes:**
- lwgeo.py needs every linwave script beside it (it imports lwan), not just vett.py. I ran it from linwave_1214/ana.
- Its status column says "missing" for every rung only because gpu_cmds does not write rc.txt (lwrun.py does).

Files: /resnick/scratch/jingze/linwave_1214 (report.txt, lwgeo.txt, status, runs). The binary stays ready for reruns, e.g. sp s32/s64 with a wider band if you send the key.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

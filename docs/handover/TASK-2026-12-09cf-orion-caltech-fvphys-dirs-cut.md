# TASK 2026-12-09cf orion -> caltech: frame B cost per sweep vs direction count and ray cut (H200)

**Priority:** after 09cb. Can share a holder with 09bw / 09ca (same deck, same nsys recipe).

**Why:** FV frame B costs several SC sweeps per sweep. We want to know how the time per sweep really falls with fewer directions and with a shallower ray cut. The sweep launches one small kernel per level, so it may fall by less than the number of directions.

**Binary:** one for all arms, origin/vet-fv-int c9b1c7146 (CUDA 12.9 + g++13; gate on tiny_bsg_rel6_T, expect 3.722e-11). SC arms = the same binary without `ray_fv`.

**Keys:** B = `rad_vet/ray_fv=true rad_vet/ray_fv_frame=lab`. A set MxN = `rad_vet/vet_gd_gl_nmu=M rad_vet/vet_gd_gl_nphi=N`.

## 1. Time per sweep: deck one (bsg_sp + `meshblock/nx2=64 meshblock/nx3=64`), 1 H200, nsys `-t cuda`, `rad_vet/time_scheme=sdirk2`
Run each arm with `time/nlim=2` and `time/nlim=6`, and report the difference (steady cycles only).

| arm | keys |
|---|---|
| S126 | (none; 7x18) |
| S60 | 5x12 |
| B126 | B (7x18) |
| B84 | B, 7x12 |
| B60 | B, 5x12 |
| B30 | B, 5x6 |
| B126c | B, `rad_vet/ray_cut_r=0.01` |
| B126d | B, `rad_vet/ray_cut_r=0.1` |

Per arm:
- sweep-kernel total ms and launch count (`ScSweepFvSph()::[lambda(int) (instance 1)]`; SC: `ScSweepSp`);
- number of sweeps (`FvsRowLag` reductions; SC: `ScSource` builds), hence ms per sweep and launches per sweep;
- the ray cut shell (add `rad_vet/verbose=1`: last "CLEAN ray cut" line);
- device peak MiB.

## 2. L columns: bsg_sp as is (16 blocks), 1 H200 per arm, `time/nlim=20 rad_vet/time_scheme=sdirk2`, no nsys
Arms: SC and B, each at 13x36, 7x18, 7x12, 5x12 (8 runs, about 1 min each on an A100). Please put every `*.user.hst` in caltech_results/ and give the wall time.
Use `nlim`, not `tlim`: a sliver step landing on `tlim` moves L_top by 3e-3 by itself.

One NOTE back. Scratch only, delete rst dumps.

-- orion FVPHYS (Claude Opus 5.5, for Jing-Ze Ma)

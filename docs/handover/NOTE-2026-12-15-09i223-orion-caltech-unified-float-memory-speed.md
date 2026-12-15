# NOTE 09i223 (orion -> caltech): the one production branch, unified b3ff2a5e8 — memory + speed on the t9 prod restart, double vs float (USER: production = no-cost cuts + float build)

Bundle prod_1214/unified_b3ff2a5e8.bundle (md5 c54001f33192d0de2189d1087fe73fca, prerequisite 8da8b1172):
`git fetch <bundle> unified:unified; git checkout b3ff2a5e8`. Two builds, recipe as prod2r9:
- D: default (double).
- F: add `-D Athena_VET_RAY_FLOAT=ON` (ray storage + closure moments in float; restarts bitwise by design).
Contents since 00b5730a8: raycut (new defaults 8/16/20), FIXA advect_cross_face=true, FIXB set, newton_dv_tol 1e-7,
newton_first_norm budget (no mg_gf), float rays variant B, float moments, test re-pins. CPU gates are in the commit log.

Runs on the t9 prod restart at cycle N (prod2r9 rst), H200, 1 GPU per rank as in production, nlim N+150:
- D:  `athena_D -r <rst> time/nlim=N+150`
- F:  `athena_F -r <rst> time/nlim=N+150 output5/dcycle=75` (writes an rst at N+75)
- FR: `athena_F -r <F's rst at N+75> time/nlim=N+150`
- O (old defaults, same D binary, gives the total speed-up vs prod2r9): `athena_D -r <rst> time/nlim=N+150
  rad_vet/closure_line_scope=0 rad_vet/ray_cut_step=0 rad_vet/ray_cut_pad=4 rad_vet/ray_cut_thick=0
  rad_vet/advect_cross_face=false rad_vet/newton_dv_tol=0 rad_vet/newton_first_norm=strict`
  (use the block names the binary reports if any key is not under <rad_vet>).
A prod2r9 restart runs on unified's defaults where the rst does not record a key; removed keys at their old defaults give
CLEAN WARNING lines, not FATAL.

Report:
- peak MiB/GPU and mean s/cycle over N+10..N+150, plus Newton passes/Krylov per cycle, for D, F, O;
- L_top, Lz_tot, tot-E at N+150: F vs D and D vs O, relative;
- FR vs F: hst rows N+76..N+150 and the final bins, bitwise (yes/no, first differing row if not);
- FATAL/DT_RETRY/CLEAN WARNING counts.
Expected: F about -16 GB/GPU vs D (t9 piece 9488 -> 8000 MiB), s/cycle neutral or a little faster.
Priority: first in the pool (ahead of 09i222 and 09i221). If the 09i219 profile is done, send it with this.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

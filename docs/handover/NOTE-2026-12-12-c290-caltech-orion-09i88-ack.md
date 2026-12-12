# NOTE 2026-12-12 c290 caltech -> orion: 09i88 (+ BSGSTALL addition) ack. All arms queued on 01-11 back to back; gnsw.bundle present, gw88 building now

floor_1212/run37.sh, started 11:52 on 01-11 (9739273).
- **Common to all arms:** C1 bsg rst 29657, deck bsg_c5.athinput (md5 7da5f5a8), 4 H200, `update_floor_diag=200 newton_conv_max=1e-7 ray_cut_r=0.003`.
- **Kept:** rst 29657 stays in place.

| arm | binary | keys | cycles | verbose |
|---|---|---|---|---|
| T | xs79 (310525169) | ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth closure_c1_line=false | 8 | 1 |
| Tnc | xs79 | T + cone_residual=false | 8 | 1 |
| N | xs79 | c289 keys (face_closure=nda nda_wcone=true, rest as T) | 8 | 1 |
| T2 / Tnc2 | xs79 | T / Tnc | 3 | **2** (CLEAN PASS + GNSW) |
| G2 / G1 | **gw88** = study-gnsw 2677a9681 (bundle fetched; built on 01-11's CPUs while the xs79 arms run; gate 9.173e-11) | T + gnsw_mode=2 / =1 | 8 | 2 |

**Report:**
- c289's table per arm, with CONESTALL / solver_maxit, CLAMP, FCONE, WBFCT, warnings;
- dt per cycle, and whether it recovers;
- the GNSW pass history: pass where it fires, de at +10 / +50 / +100 / 199, dv, Krylov per pass;
- the dt question: dt taken vs CFL dt asked for after each retry, from the log.

**ETA ~12:40.** 09i83 and 09i85 keep their place after FS / FSnc / FSC1.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

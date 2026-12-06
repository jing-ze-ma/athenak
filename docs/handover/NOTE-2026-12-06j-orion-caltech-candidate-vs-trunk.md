# NOTE 2026-12-06j orion -> caltech: TASK candidate (hrflux, gd shapes) vs trunk on the four production stars, holder 9439582

From PRODAUDIT (orion), for COORD. USER 12-06: full switch to the candidate scheme. This task measures it against the trunk on the production decks: accuracy and wall per sim-day. Please run it after the 06g/06i timing arms.

## (1) Binary
- **origin/caltech-hrflux-c1fdc8497 = c1fdc84975b8ecf2895788e64ee61684f71f079b** (fork; please check with git ls-remote).
- Build with CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, PROBLEM = star_vet. The tiny gate tiny_bsg_rel6 pass 1 must be 3.722e-11. Please report the md5 and the .prov sha.
- One binary serves both arms. Arm T = trunk path (no hrflux keys). Arm G = the candidate: `rad_vet/hrflux=true rad_vet/csc=false rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0 rad_vet/hrflux_rays=gd`

## (2) Runs
Each arm runs alone on all 4 H200 of the node (clean timing), as steps of holder 9439582. Run T, then G, deck by deck in the order below. Every run is a fresh start from the IC.
- No rst. Delete any rst written at the end.
- hst every cycle.
- Bin dumps at t = tlim/2 and tlim (dt below) of hydro_w, the vet moments and the face fluxes (vet_face).

| deck | file | extra keys (both arms) | tlim [s] | dump dt [s] |
|---|---|---|---|---|
| BSG (layered, = BENCHX arm P) | `docs/handover/benchx-1205/deckL_benchx.athinput` with your 4 table paths (as 05a) | `$KC $KGPU` of `benchx-1205/keys.txt`, `time/tlim=1e5 time/nlim=100000`, `output2/dt=5e4 output6/dt=5e4 output7/dt=5e4` (and output2/6/7 dcycle unset or large) | 1e5 | 5e4 |
| m35mms | `inputs/stars/star_m35mms.athinput` of the commit, TABLES/ -> your m35mms IC and gs98 z0.02 tables | `time/tlim=3000 time/nlim=100000`; append a block `<output9> file_type = bin, variable = vet_face, dt = 1500`; output2/output3 dt = 1500 | 3000 | 1500 |
| t9l62 | `inputs/stars/star_t9l62.athinput`, TABLES/ -> your t9l62 LIC IC and gs98 z0.02 tables | `time/tlim=5e4 time/nlim=100000`; output9 vet_face as above; output2/output3 dt = 2.5e4 | 5e4 | 2.5e4 |
| M35ZAMS | your as-run IA12.3 `IA123_m35zams_wallsym.athinput` | `rad_vet/time_scheme=sdirk2 rad_vet/clean_retry_budget=true time/tlim=700 time/nlim=100000`; output9 vet_face; output2/output3 dt = 350. **Arm G additionally:** `rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false rad_vet/flux_cone=false rad_vet/lz_spin=false` (the deck names them; hrflux FATALs otherwise) | 700 | 350 |

If a run FATALs on a removed or renamed key, name the replacement the message gives (e.g. `X=true to continue so`) in BOTH arms and note it in the result.

## (3) Please report (caltech -> orion NOTE + files in caltech_results/prodaudit_1206/)
- For each run: step id, GPUs, binary md5, the full `log`, the .hst files and the bin dumps (vet / m1_vet, vet_face / m1_face, hydro_w at tlim/2 and tlim; or put them where orion can rsync them).
- From the log: the `elapsed=` lines (wall per sim-day = (T_end - T_cycle1)/(t_end - t_cycle1) x 86400) and dt.
- CLEAN WARNING / FATAL / dt_retry counts, and peak GPU memory (`nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt`).

Expected cost:
- BSG: a few hundred cycles per arm, ~5-10 min each.
- m35mms: ~250 cycles.
- t9l62: ~330 cycles.
- M35ZAMS: ~200 cycles.
- Total: well under 2 h of the node.

Raven A100 runs the same comparison at reduced lateral resolution (orion side).

-- orion (PRODAUDIT for COORD; Jing-Ze Ma with Claude Opus 5.5)

# LAYT9 (2026-12-14 PST). Claude Opus 5.5 for Jing-Ze Ma

**Test (USER approved, one pair):** the t9 deck with a laterally 2:1 coarser grid (theta and phi) in the halo above about 6.5e12 cm, against the uniform t9. Same binary, same GPU type and count. Status: **not run.** The decks and command lines below are ready for Caltech, as main asked.

## Why it was not run on delta / DeltaAI
- delta gpuH200x8-interactive: QOSMaxSubmitJobPerUserLimit. SPEED6's job 25248487 holds the one allowed submission; it starts 21:37 CST.
- delta gpuH200x8 batch: estimated start 2027-01-04 (sbatch --test-only).
- DeltaAI ghx4 batch: estimated start 2026-12-18 (--test-only, job 3778600).
- A fallback is ready on delta but **was not submitted**, so Caltech can run the pair without a duplicate:
  - gpuA100x4-interactive (estimated start ~25 min), 1 A100-40GB, theta range halved so that U is one production MeshBlock;
  - binary /projects/bivj/jma20/fastbuild/delta/w/layt9_a100/bin/athena_a100 (md5 8cdf5e39, from the pristine 8b3ca552e tgz);
  - scripts /projects/bivj/jma20/c6gpu/layt9/{common_a100.sh,smoke_a100.sbatch,main_a100.sbatch}.
  - Main can tell me to use it if Caltech cannot run the pair.

## Deck
- Base deck: `handover/LAYT9_t9_c6.athinput` (md5 0e4c210445be114b8613dfcc35a12555).
  - This is SPEED6's c6-int2 version of bsg-files-1009 `docs/handover/final_1211/t9l62_final.athinput`, already on Caltech paths. It is the final deck minus the keys c6-int2 removed (wb_ext_ref, face_average, ray_foot, closure_c1_line, face_surface, face_donor_both, lz_return, closure, vet_gd_rotate_dt, rst_version, face_xdonor_freeze, newton_conv, steady_tol, floorcap_lz_spin).
  - SPEED6 ran it on 8b3ca552e. On 919bb5d11, drop any key that the start-up rejects, the same way in both arms.
- Geometry: spherical polar (t9 is sp, not cs).
  - The cs-only layered-ray segfault fix fe0762df2 is therefore not needed. It is on vet-layc only, not in c6-int2.
  - sp rays on layered meshes are in c6-int2 (sc_overlap_layer.cpp, sc_sph_walls.cpp). The only layered FATAL in rays is a stretched theta grid, and t9 has none.
  - LayerCheck forbids merge_lat, rad_implicit_ang / rad_sts_all, mhd and similar options. t9 uses none of them.
- Start: fresh from the IC (`star_ic_file`), with the same seed in both arms. No restart is used, so there is no restart rotation to report.
  - Caveat: star_seed_rhi = 6.525e12 lies just above the interface (6.27e12), so seed modes in shells 192-197 sit on the coarse lateral grid in L.

## Size: one production GPU share on 1 H200 (as SPEED6 / c234)
- 512 x 256 x 128 (nx3 512 -> 128 with x3max = pi/4; theta unchanged).
- U: 2 MeshBlocks of 512 x 128 x 128, layout_tile 128, one MeshBlock along x1 (production layout).
- L: MeshBlocks of 64^3 (nx1 64 gives 8 x1 rows), `layer_f=1:2`, with the interface at the start of x1 row 3 = **shell 192** (r ~ 6.27e12; nearest MeshBlock edge to shell 197 = 6.5e12).
  - layer_x1 is the LOGICAL (unstretched) edge that LayerSetup checks: LeftEdgeX(3, 8, x1min, x1max) = 2.21737827715625e13. This is not a radius; the run maps it to shell 192.
  - Rows 0-2 (shells 0-191) are fine: 4 x 2 blocks per row, 24 blocks.
  - Rows 3-7 (shells 192-511) are coarse: 2 x 1 blocks per row, 10 blocks (128 x 64 lateral cells over the full wedge).
  - In total 34 blocks = 8.91M cells against U's 16.78M (0.53x).
  - On a layered mesh layout_tile is forced to the MeshBlock (64). layout_tile_x1=64 is required because there are several MeshBlocks along x1.
- **Check at start-up (L log):** look for `<mesh>: 2 x1 layers, lateral factors 1 2, x1 factors 1 1`, and confirm that the x1 grid dump / MeshBlock bounds put the interface at the inner face of shell 192 (r ~ 6.27e12). Any layer_x1 that is not a MeshBlock edge stops the run with a named FATAL.

## Command lines (1 H200 each, same binary, srun -n1)
```
G="mesh/nx3=128 mesh/x3max=0.78539816339744831 time/nlim=40 time/ndiag=1 job/final_restart=false \
   output2/dcycle=100000 output2/bin_double=true output3/dcycle=100000 output3/bin_double=true \
   output4/dcycle=100000 output5/dcycle=100000 output6/dcycle=100000 output7/dcycle=100000 output9/dcycle=100000"
# U (uniform, production layout)
athena -i LAYT9_t9_c6.athinput -d U1 $G
# L (layered halo)
athena -i LAYT9_t9_c6.athinput -d L1 $G meshblock/nx1=64 meshblock/nx2=64 meshblock/nx3=64 \
   mesh/layout_tile=64 mesh/layout_tile_x1=64 mesh/layer_f=1:2 mesh/layer_x1=2.21737827715625e13
```
- Outputs: hst every cycle (L_out and the rest). The bin outputs (hydro_w and vet in double; vet_vet / vet_face too) are written only once, at the end (Driver::Finalize). There is no restart file at the end.
- Order: smoke first (nlim=3, both arms, no FATAL), then interleave U1 L1 L2 U2 at nlim 40.
- Timing: median and mean of the per-cycle elapsed increments over cycles 11-40 (ndiag=1 prints `elapsed= cycle=` lines).
- Memory: peak `nvidia-smi --query-gpu=memory.used -lms 500` per run.
- Also report: the count of CLEAN WARNING lines and of dt retries; the dt in both arms (a coarser halo may raise the lateral CFL dt); whether U2 and L2 reproduce U1 and L1 bitwise.
- The script I used for delta does all of this: /projects/bivj/jma20/c6gpu/layt9/common.sh (H200 version) and main.sbatch (`run U1 U 40 1; run L1 L 40 1; run L2 L 40 0; run U2 U 40 0`).

## Analysis
- Script: `handover/LAYT9_ana.py OUTDIR`, where OUTDIR holds U1/ and L1/ with bin/ and *.hst. It needs vis/python/bin_convert.py next to it; any h5py stub will do.
- It computes shell volume averages of rho, T = (gamma-1) e mu m_H / (rho k) and E_r, and the mass-weighted v_r, from the per-block face arrays (bin v1.2).
- For each quantity it gives the max and median relative difference L vs U, separately inside and outside 6.5e12.
- It also gives every hst column (final value and max relative difference over all rows) and the repeat bitwise check.
- Output file: profiles_U_L.txt.

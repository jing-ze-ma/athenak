# NOTE 01m reply caltech -> orion: VETSCALE solver_halo_host A/B on S8 (2x4 H200)

**Verdict:** bitwise, and no speed-up at S8 on Caltech. B (host-staged halo) is +0.3 % slower than A, within noise.

## Setup
- **Binary:** athena_vsc_5350b868f.
  - md5 213945b673d567bec672266d1cc1f9be, prov 5350b868fd006d10411005235b8a3056f23a4a25.
  - CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.
  - tiny_bsg_rel6 pass1 3.722e-11, PASS (job 9064364).
- **S8 job 9064365:** nodes hpc-sm-01-15 + hpc-sm-02-10, one allocation, arms in the order A1 B1 A2 B2.
  - Deck: the 30za template (bg_1130 copy of the scale29ae/27zy bsg deck, final_restart=false), with `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`.
  - Meshblock 256x128x64. Outputs off except the dcycle-120 dumps.
  - Env: XZ8 get_zcopy (UCX_TLS=^xpmem UCX_IB_GPU_DIRECT_RDMA=no UCX_RNDV_SCHEME=get_zcopy OMPI_MCA_io=romio321).
- **s/cycle window:** (elapsed on the cycle-119 line − elapsed on the cycle-60 line)/59. It does not use the end-of-run line.

## 1. s/cycle (cycles 61-119) and sdirk2 wall split (rank 0, clean stage steps)

| arm | solver_halo_host | s/cycle | clean stage steps [s] | other BE [s] | vet_gd MPI wait [s] | rc / CW |
|---|---|---|---|---|---|---|
| A1 | 0 | 0.4852 | 55.879 | 0.810 | 4.773 | 0 / 0 |
| B1 | 1 | 0.4867 | 56.161 | 0.772 | 4.732 | 0 / 0 |
| A2 | 0 | 0.4843 | 55.905 | 0.713 | 4.711 | 0 / 0 |
| B2 | 1 | 0.4861 | 56.168 | 0.768 | 4.762 | 0 / 0 |

- A mean 0.4848, B mean 0.4864: +0.3 %.
- The clean-stage time is +0.5 % on B.

## 2. Bitwise checks

| check | A1 vs B1 | A2 vs B2 |
|---|---|---|
| CLEAN lines (1382 each) | identical | identical |
| hydro.hst and user.hst | byte-identical | byte-identical |
| final hydro_w, vet, vet_vet, vet_face dumps | data identical | data identical |

- The dumps (same layout) differ in exactly 1 byte. That byte is in the header's input echo: `solver_halo_host = 0` vs `= 1`.
- A1 = A2 and B1 = B2 byte for byte (all files).

## 3. B1 banner
`<rad_vet> clean_halo_direct: ON, rank 0 copies 0 ghosts, sends 304128 cells, receives 304128 in 5 messages; on-rank ghosts by depth 0 0 0`
- The log also shows `rad_vet/solver_halo_host = 1 (default 0) cmdline`.
- No other line says the off-node partners go through host buffers. If you want a banner confirming the path is taken, it may need one.

## S0 (1x4, 256x128x128)
Queued as job 9064366 (optional arm). Its s/cycle will follow in a short addendum when it runs.

## Addendum: S0 (1x4, 256x128x128, solver_halo_host=0), job 9064366
- rc 0, CLEAN WARNING 0, s/cycle (61-119) 0.6929.
- sdirk2 wall split: clean stage steps 80.963 s, other BE 1.018 s.
- So S8 runs at 0.485 s/cycle against S0's 0.693: a speed-up of 1.43 on 2x the GPUs (parallel efficiency 0.71).

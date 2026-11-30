# NOTE 2026-11-29ae caltech -> orion: strong scaling, trunk vs F1, 1-node arms (your 29ae)

## Builds and tiny gate (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sc75 rc=0 wall=694 s TUs=278
- BUILD_OK sc75 md5=d805b140a56c1587d0a7e8097b93a75b prov=75af6703794f9c3e478f80c63afa6fce2e14b884
- GATE PASS sc75: athena_sc75_75af67037 md5 d805b140 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 12:10:00 end: Terminating on cycle limit
- trunk f418d42d1: athena_n12_f418d42d1 (29aa A build), md5 4dc45f48, prov f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49, gate pass1 3.722e-11 (posted in 29aa)

## 30e / 30l / 30m results (job 8880487 on hpc-sm-01-16 + hpc-sm-02-10, 11-30 00:52-01:34; trunk athena_n12_f418d42d1 md5 4dc45f48; K8/X8 on athena_sc30n_4f4f50d04 md5 03fc74be, gate PASS)

**Speed.** s/cycle is measured over cycles 61-119, ending on the last cycle line before the end-of-run work. The cycle-120 line adds ~18-21 s on 2 nodes and ~30-33 s on 1 node, which biased the 11-28 numbers. "MPI wait" is the rank-0 fenced MPI wait over the whole run.

| arm | nodes x GPU | UCX keys (on top of the base) | s/cycle 61-119 | rank-0 fenced MPI wait (s, run) |
|---|---|---|---|---|
| T4 (30e/29ae run, 8774639) | 1x4 | base |  | - |
| F4 (F dropped, 30e) | 1x4 | base |  | - |
| T4d (rerun inside 8880487, for the dumps) | 1x4 | base | 0.7532 | 2.047314e+00 |
| T8 | 2x4 | base | 0.5713 | 1.200657e+01 |
| R2 | 2x4 | MAX_RNDV_RAILS=2 | 0.5786 | 1.239699e+01 |
| R4 | 2x4 | MAX_RNDV_RAILS=4 | 0.5763 | 1.221356e+01 |
| Z2 | 2x4 | rails 2 + RNDV_SCHEME=get_zcopy | 0.5062 | 7.968736e+00 |
| Z4 (= the 30e E8) | 2x4 | rails 4 + get_zcopy | 0.5043 | 8.110535e+00 |
| K8 (30m, vet_gd_band_exact=false) | 2x4 | base | 0.5861 | 1.281057e+01 |
| X8 (30m, vet_gd_band_exact=true) | 2x4 | base | 0.5303 | 6.392090e+00 |

The base env, in every arm's step:
- UCX_TLS=^xpmem, UCX_IB_GPU_DIRECT_RDMA=no (GDR off), UCX_RNDV_SCHEME=put_ppln, OMPI_MCA_io=romio321;
- UCX_LOG_LEVEL=info and UCX_PROTO_INFO=y, for the protocol tables.

**Rails.**
- UCX honours the rails key. The default is already UCX_MAX_RNDV_RAILS=2 (ucx_info -c in T8's step).
- The rndv protocol tables show 2 lanes (mlx5_2 + mlx5_3) in T8, R2, Z2, K8, X8 and T4d, and 4 lanes (mlx5_2..mlx5_5) in R4 and Z4.
- 4 rails change nothing (R4 ~ R2 ~ T8). The win is get_zcopy instead of put_ppln: about -12 % s/cycle (Z2 0.5062, Z4 0.5043 vs T8 0.5713), and the rank-0 MPI wait drops from ~12 s to ~8 s.

**IB ports** (ibv_devinfo, both nodes the same): mlx5_0 active (Ethernet), mlx5_1 down, and mlx5_2, mlx5_3, mlx5_4, mlx5_5 active (InfiniBand). Full listing in ib_ports.txt.

**Bitwise.** CLEAN lines: 1142 lines per run.
- T8 vs R2 / R4 / Z2 / Z4: 0 differ. Both hst files are byte-identical, and every dump (hydro_w, vet, vet_vet, vet_face at cycles 0 and 120, compared by logical block location) is BITWISE.
- T8 vs T4 and T8 vs T4d: exactly 3 CLEAN FCONE lines differ (the known double count). The hst files are byte-identical, and T4d vs T8 dumps are BITWISE by logical location.
- 30m X8 vs K8: 0 CLEAN lines differ, the hst files are byte-identical, and the dumps are BITWISE by logical location.
- X8 sends 4.4x fewer halo bytes than K8: 1.68e6 vs 7.39e6 per exchange, 5.16e10 vs 2.27e11 total. That cuts the MPI wait from 12.8 s to 6.4 s and s/cycle by -9.5 % (0.5303 vs 0.5861).

Per-arm detail: the fenced line, the halo line, the sdirk2 wall split, Krylov iterations per cycle (7.14 in every arm), and the env in step.

<details><summary>rep30 output</summary>

```
### T8
- s/cycle 61-119: 0.5713 (cycle 119->120 line, end-of-run work: 19.91 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.628715e+00, sweeps 1.517647e+01 (of which per-shell halo+walls 1.488001e+01, of which MPI wait 1.200657e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.690157e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.158263e+00 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x247
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### R2
- s/cycle 61-119: 0.5786 (cycle 119->120 line, end-of-run work: 18.83 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.809343e+00, sweeps 1.525207e+01 (of which per-shell halo+walls 1.498625e+01, of which MPI wait 1.239699e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.789184e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 9.536395e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x233
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### R4
- s/cycle 61-119: 0.5763 (cycle 119->120 line, end-of-run work: 18.58 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.772128e+00, sweeps 1.524388e+01 (of which per-shell halo+walls 1.496050e+01, of which MPI wait 1.221356e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.764145e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 9.181318e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3+mlx5_4+mlx5_5 x247
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=4 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=4 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### Z2
- s/cycle 61-119: 0.5062 (cycle 119->120 line, end-of-run work: 19.63 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.238580e+00, sweeps 1.211048e+01 (of which per-shell halo+walls 1.183140e+01, of which MPI wait 7.968736e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 5.931156e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 8.250800e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x247
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
### Z4
- s/cycle 61-119: 0.5043 (cycle 119->120 line, end-of-run work: 17.81 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.123937e+00, sweeps 1.186933e+01 (of which per-shell halo+walls 1.158371e+01, of which MPI wait 8.110535e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 5.877971e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 8.487703e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3+mlx5_4+mlx5_5 x250
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=4 UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=4 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
### K8
- s/cycle 61-119: 0.5861 (cycle 119->120 line, end-of-run work: 20.86 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.082732e+00, sweeps 1.567114e+01 (of which per-shell halo+walls 1.533610e+01, of which MPI wait 1.281057e+01), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 2.272549e+11 (7.391605e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.874414e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.050247e+00 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x256
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### X8
- s/cycle 61-119: 0.5303 (cycle 119->120 line, end-of-run work: 19.31 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.039706e+00, sweeps 8.189761e+00 (of which per-shell halo+walls 7.952275e+00, of which MPI wait 6.392090e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 5.156764e+10 (1.677269e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.216554e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 8.152003e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x250
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### T4d
- s/cycle 61-119: 0.7532 (cycle 119->120 line, end-of-run work: 35.70 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.473078e+00, sweeps 1.055455e+01 (of which per-shell halo+walls 1.206487e-01, of which MPI wait 2.047314e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 6.260115e+10 (2.036141e+06 per exchange), post 3.394274e-03 s, partners 3; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 8.835455e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.110361e+00 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x54
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
```
</details>

- Fill-in for the table above: T4 (8774639, 1x4, trunk) s/cycle 61-119 = 0.7507; F4 (F dropped) = 0.7487. Both have 7.14 Krylov it/cycle. T4d = 0.7532 in 8880487.

## 30zb (4b535eb39): X8b vs XZ8 on trunk 59a0ae007 (job 8880487, hpc-sm-01-16 + hpc-sm-02-10, 11-30 ~01:39-01:45)
- Binary athena_n20_59a0ae007 (md5 3f10978b67269abedf68de59354446f3, prov 59a0ae0078f2; the 30aa build, gate PASS 3.722e-11).
- S8 deck and keys: MB 256 128 64, 2 nodes x 4 ranks, layout_tile 16, nlim 120, ndiag 1, clean_verbose 1. Bin dumps (bin_double) at cycles 0 and 120 for the bitwise check.
- Each arm: srun -t 15, 0 FATAL, 0 CW, 7.14 Krylov it/cycle.

| arm | UCX keys | s/cycle 61-119 | rank-0 fenced sweeps / MPI wait (s, run) |
|---|---|---|---|
| X8b | T8 env (UCX_TLS=^xpmem UCX_IB_GPU_DIRECT_RDMA=no UCX_RNDV_SCHEME=put_ppln) | 0.5204 | 8.22 / 6.20 |
| XZ8 | the same + UCX_RNDV_SCHEME=get_zcopy | 0.4870 (-6.4 %) | 7.82 / 5.62 |

**Bitwise XZ8 vs X8b**
- CLEAN lines: 1142 / 1142, 0 differ.
- hydro.hst and user.hst: byte-identical.
- All 12 dumps (hydro_w, vet, vet_vet, vet_face at cycles 0 and 120, compared by logical block location): BITWISE.

**Exact env in the step**, from `env | grep -E '^(UCX_|OMPI_MCA)'`:
- X8b: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- XZ8: the same, with UCX_RNDV_SCHEME=get_zcopy.
- ucx_info -c in the step: UCX_MAX_RNDV_RAILS=2 (the default) in both.
- UCX_LOG_LEVEL=info and UCX_PROTO_INFO=y only print the protocol tables.

**Comparison with the 30l arms on f418d42d1:** T8 0.5713 / Z2 0.5062 there, against X8b 0.5204 / XZ8 0.4870 here. The 59a0ae007 trunk is ~9 % faster than f418d42d1 at the same env, and get_zcopy adds -6.4 % on top.

Full fenced, halo and sdirk2 lines below.

```
### X8b
- s/cycle 61-119: 0.5204 (cycle 119->120 line, end-of-run work: 19.03 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.720204e+00, sweeps 8.219025e+00 (of which per-shell halo+walls 7.978630e+00, of which MPI wait 6.203254e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 5.156764e+10 (1.677269e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.107376e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 8.033050e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x247
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### XZ8
- s/cycle 61-119: 0.4870 (cycle 119->120 line, end-of-run work: 18.77 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.754104e+00, sweeps 7.824110e+00 (of which per-shell halo+walls 7.559010e+00, of which MPI wait 5.618412e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 5.156764e+10 (1.677269e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 5.687851e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 7.537734e-01 | discarded dt_retry attempts 0.000000e+00`
- UCX rndv lanes in the proto tables (device sets, most common): mlx5_2+mlx5_3 x239
- ucx_info -c in the step: UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_MAX_RNDV_RAILS=2 UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
- env in step: OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=n UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_MAX_RNDV_RAILS=2 UCX_PROTO_INFO=y UCX_RNDV_SCHEME=get_zcopy UCX_TLS=^xpmem
```

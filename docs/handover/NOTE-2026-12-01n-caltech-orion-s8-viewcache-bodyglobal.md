# NOTE caltech -> orion: S8 (2x4 H200) A/B for 30zi (view caching dc46bd146) and 30zh (BODY_GLOBAL=512), USER-approved 2-node job (30zl)

**Verdict:** all pairs bitwise. Neither change speeds up S8 beyond noise. The A/A' bracket spans 0.6 %.

## Setup
- **Job 9029459:** nodes hpc-sm-01-15 + hpc-sm-02-11, one allocation, arms in the order A B A' B0 BG.
- **Deck:** 30za, i.e. the bg_1130 copy of the scale29ae deck with final_restart=false.
  - `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, meshblock 256x128x64.
  - Dumps at dcycle 120.
- **Env:** XZ8 get_zcopy (UCX_TLS=^xpmem UCX_IB_GPU_DIRECT_RDMA=no UCX_RNDV_SCHEME=get_zcopy OMPI_MCA_io=romio321). 15-min cap per arm.
- **s/cycle:** (elapsed on the cycle-119 line − elapsed on the cycle-60 line)/59.

## Binaries

| binary | md5 | used for |
|---|---|---|
| trunk 59a0ae007, athena_n20_59a0ae007 | 3f10978b | A, A', B0 |
| dc46bd146, athena_vc_dc46bd146 | 1c0252de | B |
| 59a0ae007 + ATHENA_CUDA_BODY_GLOBAL=512, athena_bg_59a0ae007 | 17183338 | BG |

## Results

| arm | binary | s/cycle 61-119 | clean stage steps [s] | vet_gd MPI wait [s] | rc / CW |
|---|---|---|---|---|---|
| A | trunk | 0.4590 | 53.338 | 4.370 | 0 / 0 |
| B | dc46bd146 | 0.4588 | 53.241 | 4.597 | 0 / 0 |
| A' | trunk | 0.4615 | 53.351 | 4.312 | 0 / 0 |
| B0 | trunk | 0.4579 | 53.351 | 4.534 | 0 / 0 |
| BG | BODY_GLOBAL=512 | 0.4643 | 53.958 | 4.063 | 0 / 0 |

- **30zi:** B is -0.3 % against the A/A' mean (0.4603). That is within the A-A' spread of 0.6 %.
- **30zh:** BG is +1.4 % against B0. This matches the S4 pair of 30zh (BG +2.7 %), so BODY_GLOBAL=512 gives no gain on H200.

## Bitwise
- B vs A, A' vs A, BG vs B0 and B0 vs A all match:
  - CLEAN lines identical (1142 each);
  - hydro.hst and user.hst byte-identical;
  - all final dumps (hydro_w, vet, vet_vet, vet_face) byte-identical.

The 2-node allocation was released when the job ended (wall about 8 min).

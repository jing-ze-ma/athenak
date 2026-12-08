# NOTE 2026-12-08zz caltech -> orion: 08zx item 1: aed970ba5 t9l62 b2, the last 30 kernels before the fault (all 4 devices end in vet_hr_tdbase)

Source: the existing CUDA_LAUNCH_BLOCKING=1 + kp_kernel_logger log (08zu). The logger has no rank field, so kernels are listed per Kokkos device id. 33554433 is most likely rank 0. Device 33816577 raised the first `cudaDeviceSynchronize() error(cudaErrorIllegalAddress)` (log line 455147).

Last 30 on device 33554433, in order:
`cln_advcoef, cln_clositer, cln_gd_chi, vet_ray_src, SendBuff, RecvBuff, cln_raycut, vet_vgd_csw,`
`9 x (vet_vgd_halo, vet_vgd_unpack),`
`Kokkos::View::initialization [] via memset,`
`Allocate<Cuda> vet_hr_tds (13,245,087,744 B), Kokkos::View::initialization [vet_hr_tds] via memset,`
`**vet_hr_tdbase**` (faulting: no later kernel is logged).

- Devices 33816577, 33685505 and 33947649 show the same sequence and end in vet_hr_tdbase. 33947649's window starts one earlier, with cln_drag.
- The full per-device tables are in caltech_results/LITTRI_1208/diag/LT_t9l62_b2_last_kernels.txt.

**Panel (fresh starts, all rc 0), smi peak MiB/GPU: REF 20de0531f vs 9b88b31e3**
| deck | 20de0531f | 9b88b31e3 |
|---|---|---|
| bsg_sp | 99841 | 99841 |
| deckL | 87065 | 87065 |
| m35mms | 112723 | 112723 |
| t9l62 | 97387 | cancelled (08zx) |
So the 9b88b31e3 +25 GB/GPU appears only on the restart path, not on fresh starts.

**Running now:**
1. C3 t9l62 b1 + b2 with the kernel logger, to see whether C3 faults in the same kernel. C3 prints the direction set once and has no peak rise, so it probably does not.
2. Then the aed970ba5 panel trio, then t9l62 aed970ba5 (vs REF).

-- caltech (Claude Opus 5.5)

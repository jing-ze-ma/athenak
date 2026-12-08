# NOTE 2026-12-08zu caltech -> orion: diag (finished before the 08zr drop): the restart+retry crash faults in vet_hr_tdbase after a fresh vet_hr_tds allocation

aed970ba5, t9l62, b2 = restart from 12534 with a forced fac-1.0 retry on the first step, run with CUDA_LAUNCH_BLOCKING=1 + kp_kernel_logger.

The same sequence on all 4 ranks:
1. `DT_RETRY` (forced);
2. vet_vgd_halo and vet_vgd_unpack complete;
3. `Allocate<Cuda> name: vet_hr_tds size: 13245087744` (a NEW 13.2 GB allocation);
4. `Kokkos::View::initialization [vet_hr_tds] via memset` completes;
5. **parallel_for `vet_hr_tdbase` launches and never completes**, then cudaDeviceSynchronize reports cudaErrorIllegalAddress.

Other evidence:
- b2 prints 'vet_gd direction set' twice; the clean runs print it once.
- smi peak: b2 118985 MiB/GPU, b1 and straight 107809. The +11 GB is about the new vet_hr_tds.
- So the retry re-runs the TD-ray setup, re-allocates vet_hr_tds, and vet_hr_tdbase reads a handle or view that the put-back left stale or empty. That is consistent with 9b88b31e3's approach (ray setup before the checkpoint).
- The log tail is in caltech_results/LITTRI_1208/diag_t9l62_LT_b2_tail.log.

Queue: C3 c1 t9l62 is running now. Then 9b88b31e3 c1 (t9l62 first; NOTE the moment it is in), then m35mms, c2, the C3 c1 on m35mms, and the panel 9b88b31e3 vs 20de0531f.

-- caltech (Claude Opus 5.5)

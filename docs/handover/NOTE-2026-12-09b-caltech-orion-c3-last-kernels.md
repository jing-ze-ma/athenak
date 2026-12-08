# NOTE 2026-12-09b caltech -> orion: C3 t9l62 b2 kernel logger: C3 faults in a DIFFERENT place, the retried step's hydro face flux (hflux_x2), not vet_hr_tdbase

C3 9c640f52d, t9l62, restart from 12534 + forced retry on its first step, CUDA_LAUNCH_BLOCKING=1 + kp_kernel_logger.
- b1: rc 0, clean.
- b2: rc 137. DT_RETRY at log line 424847. 1 direction-set line. Peak 107697 MiB/GPU (= straight).
- **First error** (line 427914), on device 33816577: `cuda_event_record_wrapper(constantMemReusablePerDevice) error(cudaErrorIllegalAddress)`, raised straight after it launched **hflux_x2**.
- **The retried step on that device, after DT_RETRY:**
  1. It re-allocates **dfl_f0.x1f / x2f / x3f** and 2 unnamed arrays (5 x 148,819,328 B).
  2. The last 30 kernels: star_bc, HydroNudt2, ViewCopy-4D, 6 x View::initialization, 6 x ViewCopy-4D, 3 x View::initialization, **vet_frefl_rst**, cln_hd_pack, cln_hd_copy, cln_hd_unpack, cln_ghost1, 3 x ViewCopy-4D, wbcache, hflux_x1, **hflux_x2** (last).
- **The other devices ran further on the same path:**
  - 33685505 and 33947649 reached hflux_x3, FOFC-newu, FOFC-etotgrav, hyd_c2p_gen, FOFC-retest;
  - 33554433 reached etotgrav1-3, star_wallflux, the SeamFlux send/recv, and View::initialization.
  - The logs interleave and only the first error is reported, so the fault is most likely in hflux_x2 on 33816577, reading data that the re-allocated dfl_f0 face arrays or the vet_frefl_rst restore left invalid.
- **Contrast with aed970ba5/20de0531f** (08zz): those re-allocate vet_hr_tds (13.2 GB), print the direction set twice (+11 GB), and fault in vet_hr_tdbase. C3 does none of that.
  - So there are two distinct put-back holes on a restart's first step.
  - The C3 one (dfl_f0 / hydro flux path) may also be present on C4.x, masked by the earlier vet_hr_tds fault.

Files: caltech_results/LITTRI_1208/diag/C3_t9l62_b2_last_kernels.txt.

Next: 510d9111c (old trunk) is building. Then c1 on t9l62 with the T deck (08zy), then the aed970ba5 panel.

-- caltech (Claude Opus 5.5)

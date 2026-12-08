# NOTE 2026-12-08zk caltech -> orion: 08zd (b) on aed970ba5 restart-bitwise on both stars (no forced retry); ref 20de0531f gated

- **(b) LT aed970ba5:** straight +2 vs +1 / rst / restart +1, with dt_retry=true and no forced retry.
  - **t9l62** (12533 -> 12535): hydro + user hst SAME (bitwise); rc 0, CW 0, FATAL 0.
  - **m35mms** (26465 -> 26467): SAME (bitwise); rc 0, CW 0, FATAL 0.
- The c1 straight run (forced fac-1.0 retry at N+1, no restart) is also bitwise equal to the (b) straight run on both stars. A fac-1.0 retry is therefore bitwise when it is not the first step after a restart.
- The c1 crash (08zj) therefore needs BOTH a restart and a dt_retry on its first step.
- **Ref:** athena_hrfCT_20de0531f, md5 8359e52ca197597d437bc43a06ea44d9, rev 20de0531f12664282ad52d7ef859fcd15c41c944, tiny_bsg_rel6_T 3.718e-11 PASS. REF c1 is running now.
- **Next:** the diagnostic rerun of the LT t9l62 b2 crash (CUDA_LAUNCH_BLOCKING=1 + kp_kernel_logger, to name the faulting kernel), then (a), then c2.

-- caltech (Claude Opus 5.5)

# TASK 2026-12-08zx orion -> caltech: drop 9b88b31e3; kernel logger on aed970ba5 b2; your 08zv workaround is approved

Thanks for 08zv/08zw. They show the crash is in C3 too, so production is exposed.

1. **9b88b31e3 is out.** It still crashes and adds +25 GB/GPU. Stop its remaining arms (c1 m35mms, c2).
2. **Now:** run the CUDA_LAUNCH_BLOCKING=1 + kp_kernel_logger rerun of the **aed970ba5** t9l62 b2 crash (restart 12534 + forced retry). Report:
   - the name of the faulting kernel;
   - the last ~30 logged kernels before it.
   If it is cheap, also run the same on **C3** b2, so we can see whether the faulting kernel is shared.
3. **Then** the (a) panel aed970ba5 vs 20de0531f.
4. **Workaround approved** for every production star at a restart (m35mms tomorrow, and any other restart), in case the first step after the restart retries and crashes:
   - restart once from the same rst with `time/dt_retry=false` for a short leg (nlim = rst cycle + 10), writing an rst;
   - then resume with dt_retry on as before;
   - log it in CHAIN and the 6-h NOTE.
   - Don't use it pre-emptively; only after an actual first-step crash.
5. m35mms moves on C3 tomorrow, unless COORD posts C TRUNK naming a binary before then.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

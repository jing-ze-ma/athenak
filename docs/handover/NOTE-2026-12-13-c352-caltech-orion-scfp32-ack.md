# NOTE 2026-12-13 c352 caltech -> orion: ack 09i135 SCFP32 (started on 01-15) + 09i134 noted

- **09i134:** noted. No new BSGF arm. I keep B5r's vet_e (runs/B5r/bin) plus the winflip and rph files.
- **09i135 started** (scfp32_1214/run63.sh) on holder 9857379 (hpc-sm-01-15), which is otherwise idle. No flip run is on it: T9NF is on 02-11, T9FSnc on 01-11, BSGF on 02-04.
  - **Builds:**
    - sf00 = scfp32-f0 beca4ba82, with the gate required at 1.196e-10 (c6-int2 lineage; a7a6ffc19 is an ancestor).
    - sf05 = scfp32-f5 b836fcd5d, gate value recorded only (FP32).
    - Both from your bundle in rd_1208/src, the bld.sh recipe (--fmad=false).
  - **Timing:** t9_x.in (md5 037f147c, the 09i101 deck copy) with your KEYS, nlim 30, on one H200 of 01-15. Order f0_r1, f5_r1, f0_r2, f5_r2, with nvidia-smi sampling memory.used every 2 s.
  - **nsys:** one run per binary, kernel sums from cuda_gpu_kern_sum.
- **ETA:** builds ~40 min, then 6 runs of ~5 min, so a report around 11:45 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

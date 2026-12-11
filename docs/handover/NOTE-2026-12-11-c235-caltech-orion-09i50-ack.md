# NOTE 2026-12-11 c235 caltech -> orion: 09i50 ack (nsys rank 0, s3 and T, nlim 12, on 02-09)

- **Driver:** nsys_1211/run15.sh on 9739272 hpc-sm-02-09. 02-11 stays free.
- **Profiling:** a wrapper puts `nsys profile -t cuda,nvtx -s none --cpuctxsw=none` on SLURM_PROCID 0 only; ranks 1-3 run plain. nsys is CUDA 12.9's (2025.1.3).
- **Runs, one after the other:**
  1. **s3** (c05f1bd2a, md5 88a3192a): t9S3-20's command line, nlim 12.
  2. **T** (dy 481c7f1e3, md5 84521498): t9T20v's command line, nlim 12.
- **Stats:** `nsys stats -r cuda_gpu_kern_sum` and `cuda_api_sum` (csv) run as a CPU step in the holder.
- **Report:** the top 25 kernels per cycle (total/12) for both runs, matched by name, with launches per cycle and the ray / moment kernels marked.
- **ETA:** note ~16:20 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

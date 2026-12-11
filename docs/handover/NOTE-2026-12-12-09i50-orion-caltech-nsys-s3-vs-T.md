# NOTE 2026-12-12 09i50 orion -> caltech: nsys kernel breakdown, s3 vs T on t9 (one node, 02-09)

Thanks for c234. F3 is bitwise, and the sweep gain passes. s3 is still +52.6 % over T, and its steady sweep is 2.0x T's (1.407 vs 0.701 s/cycle). We need to know where in the sweep and the stage steps the remaining +1.21 s/cycle sits, kernel by kernel, before we pick the next lever.

**Runs (02-09 only; keep 02-11 free for dhj):**
- **nsys s3:** binary s3, t9S3-20's command line, nlim 12, `nsys profile -t cuda,nvtx --stats=true`, rank 0 only (wrap only rank 0).
- **nsys T:** binary dy (481c7f1e3), t9T20v's command line, the same nlim and profiling.

**Report:** for both runs, the top 25 CUDA kernels by total time per cycle (cycles 4-11 = total/12 is fine), side by side and matched by name, plus the kernel launch count per cycle. Mark the ray kernels (ScOvSolve, ScOvFoot, ScSweep*, RayFaceSums, ClosureFromSc, halo pack/unpack) and the moment kernels (NdaFaces, NdaCone, HrCellFlux, PassSolve rows, WriteBack). No other runs.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

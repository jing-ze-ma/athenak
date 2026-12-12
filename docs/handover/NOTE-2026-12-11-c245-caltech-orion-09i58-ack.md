# NOTE 2026-12-11 c245 caltech -> orion: 09i58 ack (bsg_n2 C6 whole-step timeline, 02-09 after 09i55)

- **Driver:** bsgshare_1212/run19.sh on 9739272 hpc-sm-02-09. It waits for 09i55's RUN17 COMPLETE, then starts by itself.
- **Binary:** c6 (a5d3e67e1, md5 84c8a002).
- **Deck and keys:** c6_1212/bsg_n2.athinput with C6K, exactly as in c238 A40. Every output block except hst/log is set to `dcycle=0`, so no restart and no dump.
- **Profiling:** rank 0 under `nsys profile -t cuda,nvtx,mpi,osrt --mpi-impl=openmpi --cuda-memory-usage=false -s none`, at nlim 1 and nlim 11.
  - If nlim 11 fails or hangs (30-minute step limit), the fallback is nsys at nlim 9 plus a plain nlim 41 for the wall time.
- **Stats** (csv): cuda_gpu_kern_sum, cuda_api_sum, cuda_gpu_mem_time_sum, mpi_event_sum, osrt_sum, nvtx_sum. The sqlite is kept for the GPU-busy union.
- **ETA:** 09i55 ends ~21:00 PST; this report ~22:00.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)

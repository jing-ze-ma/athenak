#!/bin/bash
# every MPI rank under nsys (cuda + nvtx, sqlite export), report rep_r<rank>; options as r0nsys3 (09i68: event trace off, no osrt/mpi)
R=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-${SLURM_PROCID:-0}}}
exec nsys profile -t cuda,nvtx -s none --cpuctxsw=none --cuda-event-trace=false --cuda-flush-interval=1000 -o rep_r$R -f true --export=sqlite "$@"

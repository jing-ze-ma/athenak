#!/bin/bash
# r0nsys.sh BIN ARGS...: MPI rank 0 under nsys (cuda + nvtx trace, sqlite export), every other rank plain.
# NSYS_OUT = report name (default rep_r0). No osrt / mpi trace (c250: those hung in setup).
R=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-${SLURM_PROCID:-0}}}
if [ "$R" = 0 ]; then
  exec nsys profile -t cuda,nvtx -s none --cpuctxsw=none -o ${NSYS_OUT:-rep_r0} -f true --export=sqlite "$@"
fi
exec "$@"

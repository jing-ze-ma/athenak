#!/bin/bash
# kt_wrap.sh: Kokkos Tools simple kernel timer on rank 0 only (SLURM_PROCID 0); other ranks run plain
[ "${SLURM_PROCID:-0}" = 0 ] && export KOKKOS_TOOLS_LIBS=/resnick/groups/carnegie_poc/jingze/cprod_1208/kt_install/lib64/libkp_kernel_timer.so
exec "$@"

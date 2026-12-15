#!/bin/bash -l
# IDORT2 (12-15): Caltech H200 GPU gate for the unified branch: vet_clean --quick + the IDORT 2-D radiation bubbles.
# usage (one H200 node, run from this directory):  bash h200_gpuq_bub.sh <athenak src tree at 00b5730a8 with kokkos> <outdir>
# Build: same toolchain as your earlier H200 builds (CUDA HOPPER90, CUDA-aware MPI, -ffp-contract=off), PROBLEM=built_in_pgens.
# Output to push back: <outdir>/{build.txt, gpuq.log, gpuq.json, bub/*/{run.log,smoke.log,in.athinput}, bub/*/bin/*.vet.*.bin}
# (the bin dumps are scored on obs against the retarded reference; 21 dumps x 3 arms, ~4 MB each).
set -u
SRC=$(readlink -f $1); OUT=$(readlink -f $2); H=$(cd "$(dirname "$0")" && pwd); mkdir -p $OUT/bub
NG=$(nvidia-smi -L | wc -l); echo "GPUs $NG" | tee $OUT/build.txt
B=$OUT/build; cmake -S $SRC -B $B -D CMAKE_BUILD_TYPE=Release -D CMAKE_CXX_COMPILER=$SRC/kokkos/bin/nvcc_wrapper \
  -D CMAKE_CXX_FLAGS=-ffp-contract=off -D Athena_ENABLE_MPI=ON -D Kokkos_ENABLE_CUDA=On -D Kokkos_ARCH_HOPPER90=On \
  -D Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC=OFF -D Athena_M1_VGD_NMAX=4096 -D PROBLEM=built_in_pgens > $OUT/cmake.log 2>&1 \
  && make -C $B -j 32 athena > $OUT/make.log 2>&1 || { echo BUILD FAIL | tee -a $OUT/build.txt; exit 1; }
X=$B/src/athena; echo "sha $(git -C $SRC rev-parse --short=9 HEAD 2>/dev/null) md5 $(md5sum < $X | cut -c1-32)" | tee -a $OUT/build.txt
# single-rank runs launched inside a SLURM step have no PMI: strip the SLURM/PMI/PMIx variables (as the quick suite does)
nopmi() { env $(env | awk -F= '/^(SLURM_|PMI_|PMIX_|OMPI_|PALS_)/{printf "-u %s ", $1}') "$@"; }
# 1) bubbles: one arm per GPU (GPUs 1..3 if available; GPU 0 is left to the quick suite), 3-cycle smoke first
bub() {  # name gpu deck [overrides]
  n=$1; g=$2; d=$3; shift 3; R=$OUT/bub/$n; mkdir -p $R; cp $H/decks/$d $R/in.athinput; cd $R
  CUDA_VISIBLE_DEVICES=$g nopmi $X -i in.athinput "$@" time/nlim=3 -d smoke > smoke.log 2>&1; s=$?
  f=$(grep -ac FATAL smoke.log); echo "$n smoke rc $s FATAL $f" >> $OUT/bub/status.txt; [ $s = 0 ] && [ $f = 0 ] || return
  rm -rf smoke; t0=$(date +%s.%N); CUDA_VISIBLE_DEVICES=$g nopmi $X -i in.athinput "$@" > run.log 2>&1; rc=$?
  awk -v a=$t0 -v b=$(date +%s.%N) 'BEGIN{printf "wall %.3f s\n", b-a}' > wall.txt
  echo "$n rc $rc $(grep -a cycle= run.log | tail -1 | cut -c1-90) FATAL $(grep -ac FATAL run.log) CW $(grep -ac 'CLEAN WARNING' run.log)" >> $OUT/bub/status.txt
}
g() { echo $(( NG > 1 ? 1 + ($1 % (NG - 1)) : 0 )); }
( bub k3_rot $(g 0) bub_FIN3_r100k3.athinput; ) &
( bub k5_rot $(g 1) bub_FIN3_r100k5.athinput; ) &
( bub bubu_rot $(g 2) bubu_FIN3_r100.athinput; ) &
# 2) vet_clean --quick on GPU 0 (multi-rank tests need CUDA-aware MPI; bse's openmpi was not, 7 rc-139 crashes there)
cd $OUT; export OMP_PROC_BIND=false PYTHONDONTWRITEBYTECODE=1
CUDA_VISIBLE_DEVICES=0 python3 $SRC/tests/vet_clean/run_tests.py --exe $X --quick --jobs 2 --threads 4 \
  --workdir $OUT/gpuq_runs --record $OUT/gpuq.json > $OUT/gpuq.log 2>&1; echo "gpuq rc $?" >> $OUT/build.txt
wait; cat $OUT/bub/status.txt; tail -3 $OUT/gpuq.log

#!/bin/bash
# build.sh KOKKOS BUILD OUT [-DRR=double ..]: one program of this folder (SRC, default trk_bench)
# for a CUDA card, against the Kokkos of a finished build: KOKKOS its source, BUILD its folder in
# the build tree.  g++ and nvcc are those on the PATH, ARCH the card's (default sm_90).  Prints
# the registers and stack of the walk and book kernels.
K=$1 B=$2 O=$3; [ $# -ge 3 ] || { echo "build.sh KOKKOS BUILD OUT [compiler flags]"; exit 1; }
shift 3; export NVCC_WRAPPER_DEFAULT_COMPILER=$(which g++)
$K/bin/nvcc_wrapper -ffp-contract=off --fmad=false -O3 -DNDEBUG -std=c++17 -extended-lambda \
  -Wext-lambda-captures-this -arch=${ARCH:-sm_90} -DKOKKOS_DEPENDENCE "$@" \
  -I$B -I$B/core/src -I$K/core/src -I$K/tpls/desul/include -I$K/tpls/mdspan/include \
  $(dirname $0)/${SRC:-trk_bench}.cpp -o $O $B/core/src/libkokkoscore.a -lcuda -lcudart -ldl \
  -lpthread && cuobjdump --dump-resource-usage $O | grep -E "REG|Function" | paste - - |
  grep -E "Walk|Book" |
  sed -E 's/.*(Walk[^ ]{0,14}|Book[^ ]{0,8}).*REG:([0-9]+).*STACK:([0-9]+).*/\1 REG \2 STACK \3/'

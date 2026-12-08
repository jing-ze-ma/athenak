#!/bin/bash
# bld2.sh (TASK 08zd): littri aed970ba5 (athena_hrfLT_aed970ba5) and reference 20de0531f (athena_hrfCT_20de0531f), 08v recipe (no -D; LB2 + PREFETCH defaults);
# serial CPU steps in 9439582 (-c 12, 30G: only 16 CPUs / ~40G free beside m35mms .158, so not in parallel); gate tiny_bsg_rel6_T (3.718e-11) 1 H200 overlap in 9587085
J=/resnick/groups/carnegie_poc/jingze; P=$J/lt_1208; export GDECK=$J/cprod_1208/gate_rel6_T.athinput GREF=3.718e-11; B=$J/wt_orion1121/bin
WT=hrfLT CMX= $P/bxc4.sh hrfLT aed970ba5 9439582 hpc-sm-02-11 12 9587085 hpc-sm-02-04 >> $P/bld.out 2>&1
# build dir build_hrfCT (named after T) inside worktree hrfCT2 -> binary athena_hrfCT_20de0531f
WT=hrfCT2 CMX= $P/bxc4.sh hrfCT 20de0531f 9439582 hpc-sm-02-11 12 9587085 hpc-sm-02-04 >> $P/bld.out 2>&1
for b in athena_hrfLT_aed970ba5 athena_hrfCT_20de0531f; do [ -f $B/$b.prov ] && echo "VET_VGD_CUDA_LB / VET_VGD_SHELL_PREFETCH: rev defaults (Hopper LB 2, PREFETCH 2); CMAKE_CXX_FLAGS=-ffp-contract=off" >> $B/$b.prov; done
echo "BLD2 DONE" >> $P/bld.out

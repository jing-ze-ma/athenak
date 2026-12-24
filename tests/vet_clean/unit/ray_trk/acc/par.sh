#!/bin/bash
# par.sh BIN SET[:f|d]... : up to 4 sets on GPUs 0..3 of the t9 holder
T=/resnick/scratch/jingze/l3_1220/trk/acc; b=$1; shift; k=0; for s in "$@"; do x=${s#*:}; bash $T/go.sh 9994102 hpc-sm-01-17 $k ${b}_${x} ${s%:*}.lst ${s%:*}.log & k=$((k+1)); done; wait; cd $T; for s in "$@"; do tail -n1 ${s%:*}.log; done

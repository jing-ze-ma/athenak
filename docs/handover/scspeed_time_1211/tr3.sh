#!/bin/bash
# tr3.sh DECKDIR FP OUT BASE NEW PATCH: after lb3.sh, ONE nsys run per arm (12 cycles) -> kernel summary csv; then (bsr only, if ncu runs) Nsight Compute on
# 2 launches each of the new SC's slopes' pass, foot sums, shell kernel and the trunk's shell kernel.  NSYS / NCU: the tools' paths (default: on PATH).
D=$1; FP=$2; OUT=$3/tr_$6; B=$4; N=$5; P=$6; O=rad_vet/ray_foot=overlap; mkdir -p $OUT; OUT=$(cd $OUT && pwd); NSYS=${NSYS:-nsys}; NCU=${NCU:-ncu}
case $P in
t9) f=t9; A=;;
bsr) f=bsg_nolayers; A="mesh/nx2=64 mesh/nx3=128 mesh/x2min=1.4398966328953220 mesh/x2max=1.7016960206944713 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx1=256 meshblock/nx2=64 meshblock/nx3=128";;
bsl) f=bsg_layers; A="mesh/nx2=128 mesh/nx3=128 mesh/x2min=1.3089969389957472 mesh/x2max=1.8325957145940461 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx2=64 meshblock/nx3=64";;
esac
sed "s#@FP@#$FP#" $D/$f.athinput > $OUT/in.athinput; export OMP_NUM_THREADS=1
one() { n=$1; b=$2; x=$3; shift 3; mkdir -p $OUT/$n; cd $OUT/$n
  timeout 400 $LAUNCH env $x $NSYS profile -t cuda -o rep -f true $b -i $OUT/in.athinput time/nlim=12 time/ndiag=1 $A "$@" < /dev/null > log 2>&1; echo "$n rc=$?"
  find . -name '*.rst' -delete; find . -name '*.bin' -delete
  timeout 300 $NSYS stats -q -r cuda_gpu_kern_sum -f csv -o ks rep.nsys-rep > st.log 2>&1; ls ks*.csv; }
one c $B ""; one b $B "" $O; one n $N "" $O; one f $N SCSPEED_FS=1 $O
if [ "$P" = bsr ]; then mkdir -p $OUT/ncu; cd $OUT/ncu
  for a in c b f; do case $a in c) b=$B; x=""; o="";; b) b=$B; x=""; o=$O;; f) b=$N; x=SCSPEED_FS=1; o=$O;; esac
    timeout 900 $LAUNCH env $x $NCU -k regex:'ScOvSolve|ScOvFoot|vet_foot_sum|ScSweepSp|ScOvSweep' --launch-skip 400 --launch-count 8 \
      --section SpeedOfLight --section Occupancy --section LaunchStats --section MemoryWorkloadAnalysis --section WarpStateStats --section SchedulerStats \
      -o ncu_$a -f $b -i $OUT/in.athinput time/nlim=6 time/ndiag=1 $A $o < /dev/null > log_$a 2>&1; echo "ncu $a rc=$?"
    find . -name '*.rst' -delete; find . -name '*.bin' -delete; timeout 300 $NCU -i ncu_$a.ncu-rep --page details --csv > ncu_$a.csv 2>/dev/null; done; fi
echo TRDONE

#!/bin/bash
# tr4.sh DECKDIR FP OUT BASE NEWL NEWH PATCH: one nsys run per arm (12 cycles) -> kernel summary csv (cuda_gpu_kern_sum).  NSYS: nsys's path (default: on PATH).
D=$1; FP=$2; OUT=$3/tr_$7; B=$4; L=$5; H=$6; P=$7; O=rad_vet/ray_foot=overlap; mkdir -p $OUT; OUT=$(cd $OUT && pwd); NSYS=${NSYS:-nsys}
case $P in
t9) f=t9; A=;;
bsr) f=bsg_nolayers; A="mesh/nx2=64 mesh/nx3=128 mesh/x2min=1.4398966328953220 mesh/x2max=1.7016960206944713 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx1=256 meshblock/nx2=64 meshblock/nx3=128";;
bsl) f=bsg_layers; A="mesh/nx2=128 mesh/nx3=128 mesh/x2min=1.3089969389957472 mesh/x2max=1.8325957145940461 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx2=64 meshblock/nx3=64";;
esac
sed "s#@FP@#$FP#" $D/$f.athinput > $OUT/in.athinput; export OMP_NUM_THREADS=1
one() { n=$1; b=$2; shift 2; mkdir -p $OUT/$n; cd $OUT/$n
  timeout 600 $LAUNCH $NSYS profile -t cuda -o rep -f true $b -i $OUT/in.athinput time/nlim=12 time/ndiag=1 $A "$@" < /dev/null > log 2>&1; echo "$n rc=$?"
  find . -name '*.rst' -delete; find . -name '*.bin' -delete
  timeout 300 $NSYS stats -q -r cuda_gpu_kern_sum -f csv -o ks rep.nsys-rep > st.log 2>&1; ls ks*.csv; }
one c $B; one b $B $O; one l $L $O; one h $H $O; echo TRDONE

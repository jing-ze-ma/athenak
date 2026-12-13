#!/bin/bash
# orion 09i103: build cb02 (base a7a6ffc19) + cf02 (option A 02e306372) on 01-15; time cb01 (c311 base, node reference), cb02, cf02 back to back on the 1-GPU holder 9939423 (hpc-sm-02-16)
W=/resnick/scratch/jingze/c2sweepA_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
mk() { local t=$1 s=$2; [ -e $C/$t ] && { st "tag $t exists: STOP"; return 1; }
 git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; return 1; }
 [ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; return 1; }
 cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate not 9.173e-11: STOP"; return 1; }; }
mk cf02 02e306372 || exit 1; H=9939423 N=hpc-sm-02-16
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
KEYS="mesh/nx1=512 meshblock/nx1=512 mesh/nx2=128 mesh/nx3=128 meshblock/nx2=128 meshblock/nx3=128 mesh/layout_tile=128 output2/dcycle=100000 output3/dcycle=100000 output4/dcycle=100000 time/ndiag=1 rad_vet/verbose=1 time/nlim=24"
run() { local n=$1 b=$2; local D=$W/run_$n; mkdir -p $D; cd $W; st "$n start $(md5sum < $b | cut -c1-8)"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:1 -J smiA bash -c 'nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 2000' > $W/smi_$n.txt 2>/dev/null & local sp=$!
 srun --overlap --jobid=$H -w $N -N1 -n1 -c7 --mem=100G --gres=gpu:nvidia_h200:1 --mpi=pmix -t 60 -J c2A_$n env OMP_NUM_THREADS=1 $b -i $W/t9_x.in -d $D $KEYS < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
run ref $C/bin/athena_fv_cb01_8218eada9; run base $C/bin/athena_fv_cb02_a7a6ffc19; run fix $C/bin/athena_fv_cf02_02e306372
st "RUN41b COMPLETE"

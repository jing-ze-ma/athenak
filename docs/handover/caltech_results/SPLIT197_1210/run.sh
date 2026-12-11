#!/bin/bash
# orion 09i18: key split for t9F's shell-197 front; fresh deck, 0 -> 100, 7710ad170; vet_e double at 0, 50, 100
W=/resnick/scratch/jingze/split197_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_dv_7710ad170; st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
O="time/nlim=100 time/ndiag=1 output2/dt=1e30 output3/variable=vet_e output3/id=vet_e output3/dcycle=50 output3/bin_double=true output9/dt=1e30 output5/dt=1e30 output6/dt=1e30 output7/dt=1e30"
run() { local n=$1 H=$2 N=$3; shift 3; local D=$W/runs/$n; mkdir -p $D; cd $D; st "$n start $N [$*]"
 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J s7_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -i $W/deck.athinput -d $D $O "$@" < /dev/null > log 2>&1; local rc=$?
 st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) FATAL $(grep -c FATAL log) $(grep '^elapsed=' log | tail -1)"; }
A="rad_vet/face_average=depth"; FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"; OV="rad_vet/ray_foot=overlap"; C8="rad_vet/closure_c1_line=false"
( run sF-o 9650876 hpc-sm-02-11 $A $C8 $FS; run sF-fs 9650876 hpc-sm-02-11 $A $OV $C8 ) &
( run sF-c8 9739272 hpc-sm-02-09 $A $OV $FS; run sF-fa 9739272 hpc-sm-02-09 $OV $C8 ) &
wait; st "RUNS COMPLETE"

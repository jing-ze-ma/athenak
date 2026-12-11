#!/bin/bash
# orion 09i12: fresh t9l62 from the IC (final_1209/decks_c4/t9l62_final.athinput), 0 -> 500, restart every 100. t9T trunk 481c7f1e3 on 9650876; t9F test 7710ad170 (+ 09i4 keys) on 9739272 after 09i9's timing
W=/resnick/scratch/jingze/fresh_1210 C=/resnick/scratch/jingze/cand4_1209; st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
O="time/nlim=500 time/ndiag=1 output2/dt=0 output2/dcycle=100 output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true output9/variable=vet output9/id=vet output9/dt=0 output9/dcycle=100 output9/bin_double=false output5/dt=0 output5/dcycle=100 output6/dt=1e30 output7/dt=1e30"
run() { local n=$1 b=$2 H=$3 N=$4; shift 4; local D=$W/runs/$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-32) $N [$*]"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt 2>/dev/null & local sp=$!
 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 150 -J fr_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -i $W/deck.athinput -d $D $O "$@" < /dev/null > log 2>&1; local rc=$?; kill $sp
 st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) FATAL $(grep -c FATAL log) keys [$(grep -oE '(ray_foot|closure_c1_line|face_surface|face_donor_both|ray_cut_r) = [a-z0-9.]+' log | sort -u | tr '\n' ' ')] $(grep '^elapsed=' log | tail -1)"; }
( grep -q 'GATE PASS' $C/bld_dy.out || { st "dy gate not PASS: t9T NOT STARTED"; exit 1; }
  run t9T $C/bin/athena_fv_dy_481c7f1e3 9650876 hpc-sm-02-11 ) &
( :
  run t9F $C/bin/athena_fv_dv_7710ad170 9739272 hpc-sm-02-09 rad_vet/face_average=depth rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/face_surface=true rad_vet/face_donor_both=true ) &
wait; st "RUNS COMPLETE"

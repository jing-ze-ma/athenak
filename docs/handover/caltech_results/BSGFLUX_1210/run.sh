#!/bin/bash
# orion 09hr: evolved bsg, 05c3172b0. run.sh HOLDER NODE try | arms
W=/resnick/scratch/jingze/bsgflux_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_dk_05c3172b0 R=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst H=$1 N=$2
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
go() { local n=$1; shift; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $W/bsg_evolved.athinput .; st "$n start $(md5sum < $B | cut -c1-8) $N [$*]"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J bf_$n env -u VET_SEG_RAMP -u STEADYRAYS -u NOLINE1 -u SWEEPS1 KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -r $R -i bsg_evolved.athinput "$@" -d $D < /dev/null > log 2>&1; local rc=$?; kill $sp
 st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) FATAL $(grep -c FATAL log) STUDY $(grep -c STUDY log) [$(grep -m1 'Number of parallel ranks' log)] $(grep '^elapsed=' log | tail -1)"; }
case $3 in try) go t0 time/nlim=29660 job/final_restart=false; go t1 time/nlim=29660 job/final_restart=false $FS;; arms) go b0 job/final_restart=false; go b1 $FS;; esac; st "$3 COMPLETE"

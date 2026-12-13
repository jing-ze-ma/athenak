#!/bin/bash
# orion 09i110: nsys (all 4 ranks) on 01-15, t9 + bsg production decks as c321, OT (510d9111c) vs C6 (cf02), 32 cycles, outputs off; then syn.py per rank (window 21-31) + k65 (rank 0) + nsys stats csv
W=/resnick/scratch/jingze/nsys_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15 S=/resnick/scratch/jingze/speedc6_1212
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
off() { grep -o '^<output[0-9]*>' $1 | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' '; }
run() { local n=$1 b=$2 dk=$3; shift 3; local D=$W/$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) deck $(md5sum < $dk | cut -c1-8)"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J ns_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $W/allnsys.sh $b -i $dk -d $D time/ndiag=1 output1/dcycle=1 $(off $dk) "$@" time/nlim=32 < /dev/null > $D/log 2>&1; local rc=$?
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) sqlite $(ls $D/*.sqlite 2>/dev/null | wc -l)"; }
OT=$C/bin/athena_fv_ot510_510d9111c C6=$C/bin/athena_fv_cf02_02e306372 BD=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
run t9_OT $OT /resnick/scratch/jingze/c5l_1211/deck.athinput rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1
run t9_C6 $C6 /resnick/scratch/jingze/c6_1212/t9l62.athinput rad_vet/verbose=1
run bsg_OT $OT $BD rad_vet/verbose=1
run bsg_C6 $C6 /resnick/scratch/jingze/c6_1212/bsg_n2.athinput rad_vet/verbose=1
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=100G --gres=none -t 60 bash -c "
for d in t9_OT t9_C6 bsg_OT bsg_C6; do cd $W/\$d; for r in 0 1 2 3; do python3 -I $S/syn.py rep_r\$r.sqlite LzTotal 21 > syn_r\$r.txt 2>&1; done; nsys stats -r cuda_gpu_kern_sum -f csv -o kern rep_r0.sqlite > /dev/null 2>&1; done
python3 -I $S/k65.py $W/t9_C6/rep_r0.sqlite $W/t9_OT/rep_r0.sqlite > $W/k65_t9_C6_OT.txt 2>&1
python3 -I $S/k65.py $W/bsg_C6/rep_r0.sqlite $W/bsg_OT/rep_r0.sqlite > $W/k65_bsg_C6_OT.txt 2>&1" >> $W/status 2>&1
st "RUN45 COMPLETE"

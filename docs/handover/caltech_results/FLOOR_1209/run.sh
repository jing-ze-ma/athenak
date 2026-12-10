#!/bin/bash
# bsg floor test (orion 09fu, 09fv, 09fw; approved by the USER). run.sh OLD|NEW HOLDER NODE. part 1 fresh to 2.3e5 s (-t 01:10:00), part 2 restart WITHOUT -i to 2.6e5 s
A=$1 H=$2 N=$3; W=/resnick/scratch/jingze/floor_1209; B=/resnick/scratch/jingze/cand4_1209/bin/athena_fv_cn_e051223e2; D=$W/runs/$A
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
st() { echo "$(date '+%F %T') $A $*" >> $W/status; }
[ $A = OLD ] && F="hydro/dfloor=6.15245e-14 hydro/pfloor=8.9014e-3" || F="hydro/dfloor=1e-16 hydro/pfloor=1e-12"
K="rad_vet/advect_face=hydro rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic hydro/wb_ext_ref=true rad_vet/lz_return=star output5/dt=0 output5/dcycle=10000000"
S() { OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 100 -J fl_$A env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B "$@" < /dev/null; }
mkdir -p $D; cd $D; cp $W/deck.athinput .; st "part 1 start md5 $(md5sum < $B | cut -c1-8) deck $(md5sum < deck.athinput | cut -c1-8) $H $N $F"
S -i deck.athinput -d $D -t 01:10:00 $K $F time/tlim=2.3e5 > log1 2>&1; r=$?; st "part 1 done rc=$r $(grep -hoE 'Terminating on [a-z ]+' log1 | head -1) CW $(grep -c 'CLEAN WARNING' log1) RETRY $(grep -c '^DT_RETRY' log1) $(grep '^elapsed=' log1 | tail -1)"
cp bsg3d.user.hst user_part1.hst; cp bsg3d.hydro.hst hydro_part1.hst; grep -q 'Terminating on time limit' log1 || { st "part 1 did not reach 2.3e5: NO part 2"; st "ALL DONE"; exit; }
R=$(ls -t rst/*.rst | head -1); st "part 2 start $R (no -i)"; S -r $R -d $D time/tlim=2.6e5 > log2 2>&1; r=$?; st "part 2 done rc=$r $(grep -hoE 'Terminating on [a-z ]+' log2 | head -1) CW $(grep -c 'CLEAN WARNING' log2) RETRY $(grep -c '^DT_RETRY' log2) $(grep '^elapsed=' log2 | tail -1)"; st "ALL DONE"

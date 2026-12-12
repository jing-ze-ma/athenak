#!/bin/bash
# 09i88 follow-up: the failing solve is N (face_closure=nda) only: N2 (xs79 verbose 2, 3 cycles), NG2 / NG1 (gw88 + gnsw_mode 2 / 1, N keys, verbose 2, 8 cycles)
W=/resnick/scratch/jingze/floor_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9739273 N=hpc-sm-01-11
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
X=$C/bin/athena_fv_xs79_310525169 GW=$C/bin/athena_fv_gw88_2677a9681 G=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst DK=/resnick/scratch/jingze/c5l_1211/bsg_c5.athinput
BASE="rad_vet/update_floor_diag=200 rad_vet/newton_conv_max=1e-7 rad_vet/ray_cut_r=0.003"
KT="rad_vet/ray_foot=overlap rad_vet/face_closure=trunk rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false"
KN="rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false"
run() { local n=$1 b=$2 nl=$3; shift 3; local D=$W/runs/$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8)"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J fl88_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -r $G -i $DK -d $D time/nlim=$nl time/ndiag=1 job/final_restart=false output8/dcycle=1000000000 $BASE "$@" < /dev/null > log 2>&1; local rc=$?
 st "$n done rc=$rc FATAL $(grep -ac FATAL log) $(grep -a '^elapsed=' log | tail -1)"
 grep -aE 'WBFDIAG|WBFD2|WBFCT|STAGEPOS|CLEAN FCONE|stage fallback|CLEAN CLAMP|CLEAN WARNING|^CLEAN cycle|CLEAN FALLBACK|OLDVEC|CONESTALL|maxit|RETRY|^elapsed=|dt_retry|GNSW' log > $W/${n}_lines.txt; }
run N2 $X 29660 $KN rad_vet/verbose=2
run NG2 $GW 29665 $KN rad_vet/gnsw_mode=2 rad_vet/verbose=2
run NG1 $GW 29665 $KN rad_vet/gnsw_mode=1 rad_vet/verbose=2
st "RUN38 COMPLETE"

#!/bin/bash
# orion 09i87: rd82 (39e5dd038) from C1 bsg rst 29657 (prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst), 8 cycles, 4 H200 on 01-11, C6 recipe keys of the 09i65 bsg C6 runs + verbose=1 update_floor_diag=200; c5l bsg_c5 deck (as bC5L); no dumps
W=/resnick/scratch/jingze/floor_1212 C=/resnick/scratch/jingze/cand4_1209 H=9739273 N=hpc-sm-01-11
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
B=$C/bin/athena_fv_rd82_39e5dd038 G=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst DK=/resnick/scratch/jingze/c5l_1211/bsg_c5.athinput
C6R="rad_vet/ray_foot=overlap rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1 rad_vet/update_floor_diag=200"
OB="time/nlim=29665 time/ndiag=1 job/final_restart=false output8/dcycle=1000000000"
D=$W/runs/F8; mkdir -p $D; cd $D; st "F8 start $(md5sum < $B | cut -c1-8) deck $(md5sum < $DK | cut -c1-8)"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J fl87 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -r $G -i $DK -d $D $OB $C6R < /dev/null > log 2>&1; rc=$?
st "F8 done rc=$rc FATAL $(grep -ac FATAL log) $(grep -a '^elapsed=' log | tail -1)"
grep -aE 'WBFDIAG|WBFD2|WBFCT|STAGEPOS|CLEAN FCONE|stage fallback|CLEAN CLAMP|CLEAN WARNING|^CLEAN cycle|CLEAN FALLBACK|OLDVEC' log > $W/F8_lines.txt; st "RUN36 COMPLETE $(wc -l < $W/F8_lines.txt) lines"

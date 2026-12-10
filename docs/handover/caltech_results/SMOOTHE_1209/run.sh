#!/bin/bash
# orion 09gd: landing pair on the m35zams start
W=/resnick/scratch/jingze/smooth_1209; H=9587085 N=hpc-sm-02-04; C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_cw_f10455807
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q 'BLD DONE' $C/bld_cw.out; do sleep 2; done; grep -q 'GATE PASS' $C/bld_cw.out || { st "gate not PASS: STOP"; exit 1; }
K="time/nlim=60 time/ndiag=1 output2/dt=1e30 output3/variable=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true output5/dt=1e30 output5/dcycle=100000 output6/dt=1e30 output7/dt=1e30 rad_vet/advect_face=hydro hydro/wb_ext_ref=true rad_vet/lz_return=star rad_vet/newton_conv_max=1e-7"
for a in old pair; do D=$W/runs/$a; mkdir -p $D; cd $D; [ $a = old ] && k="rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth" || k="rad_vet/face_average=depth"; st "$a start $(md5sum < $B | cut -c1-32)"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J sm_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -i $W/deck.athinput -d $D $K $k < /dev/null > run.log 2>&1; st "$a done rc=$? CW $(grep -c 'CLEAN WARNING' run.log) RETRY $(grep -c '^DT_RETRY' run.log) $(grep '^elapsed=' run.log | tail -1)"; rm -f $D/rst/*.rst; done
srun --overlap --jobid=$H -w $N -N1 -n1 -c4 --mem=60G --gres=none -t 20 bash -c "cd $W; rm -f stab.out; for a in old pair; do python3 stab.py \$a runs/\$a/bin 64 >> stab.out 2>&1; done; python3 med.py < stab.out > med.out 2>&1; for a in old pair; do echo == \$a; python3 work.py runs/\$a; done > work.out 2>&1"; st "READ DONE"

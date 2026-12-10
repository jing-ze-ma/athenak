#!/bin/bash
# orion 09hf: run.sh HOLDER NODE ARM...   arms rfsd2 fsd2 ctl
W=/resnick/scratch/jingze/fsd2long_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_dj_74367cd33 R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253; V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=2 time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
# go NAME SWEEPS1 RST NLIM KEYS
go() { local n=$1 s=$2 r=$3 nl=$4; shift 4; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $C/runs/t9fin6/deck.athinput .; st "$n start $(md5sum < $B | cut -c1-8) $N SWEEPS1=$s [${RAMP:-VET_SEG_RAMP unset}] rst $(basename $r) nlim $nl"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J sw_$n env -u VET_SEG_RAMP KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 SWEEPS1=$s $RAMP $B -r $r -i deck.athinput $K time/nlim=$nl "$@" -d $D < /dev/null > log 2>&1; local rc=$?; st "$n done rc=$rc STUDY [$(grep -m1 -o 'STUDY SWEEPS1.*' log | cut -c1-60)] CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=250G --gres=none -t 40 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
L="output2/dt=1e30 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"
H=$1 N=$2; FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"; RAMP=""; L2="output2/dt=0 output2/dcycle=1000000 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"; F=/resnick/scratch/jingze
case $3 in
 fsd2) go fsd2L 2 $(ls -t $F/facesurf_1210/runs/fsd2/rst/*.rst | head -1) $((c+120)) $E3 $L2 output5/dt=1e30 $FS;;
 sw2) until grep -q 'CUT READ' $F/flipcut_1210/status; do sleep 2; done; go sw2L 2 $(ls -t $F/sweeps_1210/runs/sw2/rst/*.rst | head -1) $((c+120)) $E3 $L2 output5/dt=1e30 rad_vet/face_surface=false rad_vet/face_donor_both=false;;
esac; st "T9 $3 COMPLETE"

#!/bin/bash
# orion 09go: t9l62 wall rows, VET_WALL_NOJUMP off | on, 50 cycles each from t9fin6's final rst
H=9587085 N=hpc-sm-02-04 W=/resnick/scratch/jingze/wallnj_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_cz_1153fe067 R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q 'BLD DONE' $C/bld_cz.out; do sleep 2; done; grep -q 'GATE PASS' $C/bld_cz.out || { st "gate not PASS: STOP"; exit 1; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=1 time/ndiag=1 time/tlim=1e30"
O="output5/dt=1e30 output9/dt=1e30"; for n in 2 3 6 7; do O="$O output$n/dt=1e30 output$n/dcycle=15"; done
for a in off on; do D=$W/runs/$a; mkdir -p $D; cd $D; cp $C/runs/t9fin6/deck.athinput .; ev="VET_WALL_NOJUMP=0"; [ $a = on ] && ev="VET_WALL_NOJUMP=1"; st "$a start $(md5sum < $B | cut -c1-32) [$ev]"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J nj_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $ev $B -r $R -i deck.athinput $O $K time/nlim=$((c+50)) -d $D < /dev/null > log 2>&1; r=$?; find $D -type f -name '*.rst' -delete
st "$a done rc=$r STUDY lines $(grep -c 'VET_WALL_NOJUMP on' log) CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; done
T0=$(grep '^elapsed=' $W/runs/off/log | grep "cycle=$c " | head -1 | sed 's/.*time=\([^ ]*\).*/\1/'); st "T0=$T0"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=200G --gres=none -t 40 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; python3 wallrun.py /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt $T0 runs/off runs/on /resnick/scratch/jingze/fv_1209/sc/tests/vet_clean > wallrun.out 2>&1; for a in off on; do python3 ../smooth_1209/work.py runs/\$a; done > work.out 2>&1"; st "READ DONE"

#!/bin/bash
# orion 09i8: t9B2 (e6094f499, 09i1 t9B command) and t9C2 (ea0d02abc, 09i4 t9C command) from a copy of t9fin6 rst 15 with dt 4 ulp up; 0 -> 120 (restart) -> 300 as t9B/t9C
W=/resnick/scratch/jingze/scatter_1210 C=/resnick/scratch/jingze/cand4_1209; c=32253; st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c4 --mem=8G --gres=none -t 60 bash -c "cp $C/runs/t9fin6/rst/t9l62.00015.rst $W/t9l62.00015.rst && python3 $W/nudge.py $W/t9l62.00015.rst" > nudge.out 2>&1; st "copy + nudge rc=$? $(cat nudge.out)"; R=$W/t9l62.00015.rst
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
L2="output2/dt=0 output2/dcycle=1000000 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false output5/dt=1e30"
KB="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0 rad_vet/face_surface=true rad_vet/face_donor_both=true"
run() { local n=$1 b=$2 H=$3 N=$4 r=$5 dk=$6; shift 6; local D=$W/runs/$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) $N rst $(basename $r)"
 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 90 -J sc_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -r $r -i $dk -d $D "$@" < /dev/null > log 2>&1; local rc=$?
 st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) FATAL $(grep -c FATAL log) $(grep -m1 '^elapsed=' log) | $(grep '^elapsed=' log | tail -1)"; }
arm() { local n=$1 b=$2 H=$3 N=$4 dk=$5; shift 5
 run $n $b $H $N $R $dk "$@" time/nlim=$((c+120))
 run ${n}L $b $H $N $(ls -t $W/runs/$n/rst/*.rst | head -1) $dk "$@" time/nlim=$((c+300)); st "$n COMPLETE"; }
arm t9B2 $C/bin/athena_fv_dp_e6094f499 9650876 hpc-sm-02-11 /resnick/scratch/jingze/nf_1210/t9deck.athinput $KB rad_vet/verbose=2 $E3 $L2 &
arm t9C2 $C/bin/athena_fv_du_ea0d02abc 9739272 hpc-sm-02-09 /resnick/scratch/jingze/nf2_1210/t9deck.athinput $KB rad_vet/verbose=1 rad_vet/closure_c1_line=false rad_vet/ray_foot=overlap rad_vet/ray_cut_r=0.003 $E3 $L2 &
wait; st "RUNS COMPLETE"

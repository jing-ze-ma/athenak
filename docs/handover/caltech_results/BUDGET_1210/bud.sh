#!/bin/bash
# orion 09gs: t9l62, SWEEPS1 = 1 | 2 | 3, 24 cycles; run.sh main (9587085) | ctl (9587073)
W=/resnick/scratch/jingze/sweeps_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_di_00ff75b2e R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253; V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=2 time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
# go NAME SWEEPS1 RST NLIM KEYS
go() { local n=$1 s=$2 r=$3 nl=$4; shift 4; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $C/runs/t9fin6/deck.athinput .; st "$n start $(md5sum < $B | cut -c1-8) $N SWEEPS1=$s rst $r nlim $nl"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J sw_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 SWEEPS1=$s "VET_BUDGET=172:177,28:35,147:151;355:359,52:56,134:138" $B -r $r -i deck.athinput $K time/nlim=$nl "$@" -d $D < /dev/null > log 2>&1; local rc=$?; st "$n done rc=$rc STUDY [$(grep -m1 -o 'STUDY SWEEPS1.*' log | cut -c1-60)] CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=250G --gres=none -t 40 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
L="output2/dt=1e30 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"
H=9650876 N=hpc-sm-02-11; until [ -s $C/bld_di.out ]; do sleep 1; done; grep -q 'GATE PASS' $C/bld_di.out || { st "bud1: gate not PASS: STOP"; exit 1; }; until grep -q ' G DONE' $C/../sch_1210/status; do sleep 1; done; sleep 5
go bud1 1 $R $((c+40)) $E3 $L output5/dt=0; st "BUD1 STUDY line [$(grep -m1 'STUDY VET_BUDGET' $W/runs/bud1/log | cut -c1-120)]"
cpu "python3 budchk.py > budchk.out 2>&1; python3 $C/di/tests/vet_clean/budget.py runs/bud1 175,32,149 174,31,149 174,32,149 357,54,136 > budget.out 2>&1; python3 late1.py > late1.out 2>&1"; st "BUD1 READ"

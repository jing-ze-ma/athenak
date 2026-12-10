#!/bin/bash
# orion 09gs: t9l62, SWEEPS1 = 1 | 2 | 3, 24 cycles; run.sh main (9587085) | ctl (9587073)
W=/resnick/scratch/jingze/sweeps_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_dc_ed921d213 R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253; V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=2 time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
# go NAME SWEEPS1 RST NLIM KEYS
go() { local n=$1 s=$2 r=$3 nl=$4; shift 4; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $C/runs/t9fin6/deck.athinput .; st "$n start $(md5sum < $B | cut -c1-8) $N SWEEPS1=$s rst $r nlim $nl"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J sw_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 SWEEPS1=$s $B -r $r -i deck.athinput $K time/nlim=$nl "$@" -d $D < /dev/null > log 2>&1; local rc=$?; st "$n done rc=$rc STUDY [$(grep -m1 -o 'STUDY SWEEPS1.*' log | cut -c1-60)] CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=250G --gres=none -t 40 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
L="output2/dt=1e30 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"
until grep -q 'BLD DONE' $C/bld_dc.out; do sleep 2; done; grep -q 'GATE PASS' $C/bld_dc.out || { st "gate not PASS: STOP"; exit 1; }
if [ $1 = main ]; then H=9587085 N=hpc-sm-02-04; until grep -qE 'SMOKE PASS|STOP' $C/../ringstr_1210/status; do sleep 2; done
  go sw1 1 $R $((c+24)) $E3 $L output5/dt=0; go sw2 2 $R $((c+24)) $E3 $L output5/dt=1e30; r2=$(ls -t $W/runs/sw2/rst/*.rst | head -1)
  (cpu "python3 flipcount.py $TB $V runs/sw1 runs/sw2 > flip12.out 2>&1"; st "FLIP12 READ") & q=$!
  for s in 2 3; do go sw2e$s $s $r2 $((c+25)) $E3 output2/dt=0 output9/dt=0 output5/dt=0; done; wait $q; cpu "python3 endcheck.py $V flipcells_sw1.txt flipcells_sw2.txt runs/sw2e2 runs/sw2e3 > end.out 2>&1"; st "END READ"
  $C/../wallgrad_1210/run.sh
  go sw3 3 $R $((c+24)) $E3 $L output5/dt=0; cpu "mkdir -p three; cp flipcount.py lat_chi.py three; cd three; python3 flipcount.py $TB $V ../runs/sw1 ../runs/sw2 ../runs/sw3 > flip123.out 2>&1"; st "FLIP123 READ"; rm -f $W/../ringstr_1210/HOLD
else H=9587073 N=hpc-sm-02-09; until grep -q 'BLD DONE' $C/bld_de.out 2>/dev/null; do sleep 3; done; U="output2/dcycle=1 output2/dt=0 output2/bin_double=true output3/dt=0 output3/dcycle=1 output3/bin_double=true output9/dt=0 output5/dt=0"
  go ctl_s1 1 $R $((c+2)) $U; B=$C/bin/athena_fv_de_e939455c1; go ctl_e939 1 $R $((c+2)) $U; cd $W/runs; (for f in $(cd ctl_s1; ls bin/*.bin *.hst); do cmp ctl_s1/$f ctl_e939/$f && echo "$f equal"; done) > $W/ctl.out 2>&1; st "CTL READ $(grep -c equal $W/ctl.out) equal, $(grep -vc equal $W/ctl.out) not"; fi

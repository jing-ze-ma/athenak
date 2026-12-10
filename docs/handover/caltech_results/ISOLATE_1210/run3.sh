#!/bin/bash
# orion 09hf: run.sh HOLDER NODE ARM...   arms rfsd2 fsd2 ctl
W=/resnick/scratch/jingze/isolate_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_dm_5be9f818c R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253; V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=2 time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
# go NAME SWEEPS1 RST NLIM KEYS
go() { local n=$1 s=$2 r=$3 nl=$4; shift 4; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $C/runs/t9fin6/deck.athinput .; st "$n start $(md5sum < $B | cut -c1-8) $N SWEEPS1=$s [${RAMP:-no switch}] rst $(basename $r) nlim $nl"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J sw_$n env -u VET_SEG_RAMP -u NOLINE1 -u STEADYRAYS -u HOLD -u LINE1 -u LINE2 -u LINEW -u VET_WALL_NOJUMP -u WSTEP -u HOLDCHK KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 SWEEPS1=$s $RAMP $B -r $r -i deck.athinput $K time/nlim=$nl "$@" -d $D < /dev/null > log 2>&1; local rc=$?; st "$n done rc=$rc STUDY [$(grep -m1 -o 'Number of parallel ranks.*' log | cut -c1-60)] CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=250G --gres=none -t 40 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
L="output2/dt=1e30 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"
H=$1 N=$2; FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"; RAMP=""; L2="output2/dt=0 output2/dcycle=1000000 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"; F=/resnick/scratch/jingze
until [ -s $C/bld_dm.out ]; do sleep 2; done; grep -q 'GATE PASS' $C/bld_dm.out || { st "gate not PASS: STOP"; exit 1; }
F=/resnick/scratch/jingze/fsd2long_1210/runs; R3=$(ls $F/fsd1L/rst/*.rst | head -1); NO="output2/dt=0 output2/dcycle=10000000 output9/dt=0 output9/dcycle=10000000 output5/dt=0 output5/dcycle=10000000"; O1="rad_vet/face_surface=true rad_vet/face_one_state=true" O2="rad_vet/face_surface=true rad_vet/face_donor_both=true"
lg() { st "$1 LOG: $(grep -h 'STUDY' $W/runs/$1/log | grep -v LINEW | sort | uniq -c | sort -rn | head -8 | cut -c1-150 | tr '\n' ';')"; }
iso() { case $1 in s1) echo "NOLINE1=1 HOLD=wgmodxh";; s2) echo "NOLINE1=1 HOLD=w";; s3) echo "NOLINE1=1 HOLD=godxh";; p4) echo "HOLD=w";; p5) echo "HOLD=gmodxh";; p6) echo "LINE1=c";; s7) echo "NOLINE1=1 LINE2=none";; s3m) echo "NOLINE1=1 HOLD=m";; s3w) echo "NOLINE1=1 HOLD=gmodxh";; sx) echo "NOLINE1=1 HOLD=x";; sg) echo "NOLINE1=1 HOLD=g";; sd) echo "NOLINE1=1 HOLD=d";; so) echo "NOLINE1=1 HOLD=o";; sF) echo "NOLINE1=1 HOLD=wgodxh";; pc) echo "HOLD=c";; pA) echo "HOLD=wgmodxh";; pg) echo "HOLD=g";; pd) echo "HOLD=d";; px) echo "HOLD=x";; pm) echo "HOLD=m";; po) echo "HOLD=o";; w9) echo "WSTEP=1";; w10) echo "WSTEP=1 NOLINE1=1";; *) echo BAD;; esac; }
rd() { (cd $W; srun --overlap --jobid=$H -w $N -N1 -n1 -c4 --mem=60G --gres=none -t 20 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; python3 iso.py $1 > iso_$1.out 2>&1"; st "READ $1") & }
[ "$3" = wait ] && { shift; until grep -q 'CTL EQUAL' $W/status 2>/dev/null; do grep -q 'CTL DIFFERS' $W/status 2>/dev/null && exit 1; sleep 2; done; }
for a in $3; do while [ -e $W/HOLDALL ]; do sleep 3; done; case $a in
 ctl) RAMP="NOLINE1=1 LINEW=1"; go ctl 1 $R $((c+2)) $E3 $NO $O1; lg ctl; cpu "python3 ctl.py > ctl.out 2>&1"; if [ "$(grep -c 'cells that differ 0 ' $W/ctl.out)" = 2 ]; then st "CTL EQUAL"; else st "CTL DIFFERS: STOP"; exit 1; fi;;
 w0) RAMP="LINEW=1"; go w0 1 $R3 $((c+302)) $E3 $NO $O2; lg w0; sleep 3; cpu "python3 wchk.py w0 > w0.out 2>&1"; sleep 8; sync; cat $W/w0.out >> $W/status; grep -q 'W0 EQUAL' $W/w0.out || { st "w0 NOT EQUAL: STOP"; exit 1; };;
 w9c) RAMP="LINEW=1 WSTEP=1 HOLDCHK=1"; go w9c 1 $R3 $((c+304)) $E3 $NO $O2; lg w9c; sleep 3; cpu "python3 wchk.py w9c > w9c.out 2>&1"; sleep 8; cat $W/w9c.out | cut -c1-300 >> $W/status; grep -q 'W9C HOLDS' $W/w9c.out || { st "w9c DOES NOT HOLD: STOP"; exit 1; };;
 nwA) RAMP="NOLINE1=1 LINEW=1 VET_WALL_NOJUMP=2"; go nwA 1 $R $((c+64)) $E3 $NO $O1; lg nwA; rd nwA;;
 nwB) RAMP="NOLINE1=1 LINEW=1 VET_WALL_NOJUMP=2"; go nwB 1 $R3 $((c+340)) $E3 $NO $O2; lg nwB; rd nwB;;
 *) q=$(iso $a); [ "$q" = BAD ] && { st "$a unknown"; continue; }; RAMP="LINEW=1 $q"; go $a 1 $R3 $((c+340)) $E3 $NO $O2; lg $a; rd $a;;
esac; st "$a COMPLETE"; done; wait

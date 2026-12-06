#!/bin/bash
# pa3.sh: orion NOTE 12-06j PRODAUDIT, try 3 (m35mms/t9l62/m35zams only; output9 file id vet_face9): launched from the LOGIN shell (direct --overlap steps; try 1 nested in a -c1 driver step ran ~50x slow, see NOTE 06m); all 4 deck pairs from the start
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
HJ=9439582; ND=hpc-sm-02-11; P=$J/prodaudit_1206; BN=$J/wt_orion1121/bin/athena_hrf4_c1fdc8497
st() { echo "$(date '+%F %T') $*" >> $P/status; }
st "try 3 (direct launch; output9/id=vet_face9: in try 2 output9 and output7 both wrote <base>.vet_face.NNNNN and the tlim/2 dump was overwritten) start"
GK="rad_vet/hrflux=true rad_vet/csc=false rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0 rad_vet/hrflux_rays=gd"
. $J/benchx_1205/keys.txt
DBL="output2/bin_double=true output3/bin_double=true output9/id=vet_face9"
run() { local s=$1 a=$2; shift 2; local K="time/ndiag=1 $*"; local d=$P/$s/$a; mkdir -p $d; cd $d; cp $P/decks/$s.athinput deck.athinput
 echo "$(date '+%F %T') $s $a BIN $(cut -c1-32 $BN.md5) prov $(head -1 $BN.prov) deck $(md5sum < deck.athinput | cut -c1-8) K: $K" > run.log
 srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 150 -J pa_smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt 2>/dev/null & local SP=$!
 st "$s $a start"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$HJ -w $ND -N1 -n4 -c4 --mem=400G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 150 -J pa_${s}_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $BN -i deck.athinput $K -d $d < /dev/null > log 2>&1; local rc=$?
 kill $SP
 echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) WARNING $(grep -c 'WARNING' log) FATAL $(grep -c '### FATAL' log) last: $(grep 'cycle=' log | tail -1)" >> run.log
 echo "rst before delete: $(find $d -name '*.rst' | wc -l)" >> run.log; find $d -name '*.rst' -delete
 st "$s $a done: $(tail -2 run.log | head -1 | cut -c1-160)"; }
BK="$KC $KGPU time/tlim=1e5 time/nlim=100000 output2/dt=5e4 output3/dt=5e4 output6/dt=5e4 output7/dt=5e4"
MK="time/tlim=3000 time/nlim=100000 output2/dt=1500 output3/dt=1500 $DBL"
run m35mms T $MK; run m35mms G $MK $GK
TK="time/tlim=5e4 time/nlim=100000 output2/dt=2.5e4 output3/dt=2.5e4 $DBL"
run t9l62 T $TK; run t9l62 G $TK $GK
ZK="rad_vet/time_scheme=sdirk2 rad_vet/clean_retry_budget=true time/tlim=700 time/nlim=100000 output2/dt=350 output3/dt=350 $DBL"
run m35zams T $ZK; run m35zams G $ZK $GK rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false rad_vet/flux_cone=false rad_vet/lz_spin=false
st "ALL DONE"

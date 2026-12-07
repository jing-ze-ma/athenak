#!/bin/bash
# pnlC.sh (from pnl.sh): orion TASK 12-07a + addendum C, H200 panel; run from the LOGIN shell (direct srun --overlap steps in holder 9439582, never nested); each run alone on 4 H200
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
HJ=9439582; ND=hpc-sm-02-11; X=$J/panel_1207; D=$J/prodaudit_1206/decks
st() { echo "$(date '+%F %T') $*" >> $X/status; }
# ADDENDUM 2 (USER via orion 12-07, commit 50ed83b37): binary A only bsg T + bsg A (pnl.sh killed after bsg A started); finish bsg A here, then binary C T/A/C on all 4 decks
d=$X/athena/bsg/A; while kill -0 302001 2>/dev/null; do sleep 10; done; kill 301999 2>/dev/null
echo "$(date '+%F %T') rc=? (driver restarted; see log) end: $(grep -hoE 'Terminating on [a-z ]+' $d/log | head -1) CW $(grep -c 'CLEAN WARNING' $d/log) WARNING $(grep -c 'WARNING' $d/log) FATAL $(grep -c '### FATAL' $d/log) last: $(grep '^elapsed=' $d/log | tail -1)" >> $d/run.log
echo "rst/bin before delete: $(find $d \( -name '*.rst' -o -name '*.bin' \) | wc -l)" >> $d/run.log; find $d \( -name '*.rst' -o -name '*.bin' \) -delete
st "athena_hrfA_056b79109 bsg A done: $(tail -2 $d/run.log | head -1 | cut -c1-170)"
. $J/benchx_1205/keys.txt
OFF="output2/dt=1e30 output3/dt=1e30 output6/dt=1e30 output7/dt=1e30"
run() { local bn=$1 s=$2 a=$3; shift 3; local BN=$J/wt_orion1121/bin/$bn K="time/ndiag=1 $*"; local d=$X/C/$s/$a; mkdir -p $d; cd $d; cp $D/$s.athinput deck.athinput
 echo "$(date '+%F %T') $bn $s $a BIN $(cut -c1-32 $BN.md5) prov $(head -1 $BN.prov) deck $(md5sum < deck.athinput | cut -c1-8) K: $K" > run.log
 srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 200 -J pn_smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt 2>/dev/null & local SP=$!
 st "$bn $s $a start"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$HJ -w $ND -N1 -n4 -c4 --mem=400G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 200 -J pn_${s}_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $BN -i deck.athinput $K -d $d < /dev/null > log 2>&1; local rc=$?
 kill $SP
 echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) WARNING $(grep -c 'WARNING' log) FATAL $(grep -c '### FATAL' log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
 echo "rst/bin before delete: $(find $d \( -name '*.rst' -o -name '*.bin' \) | wc -l)" >> run.log; find $d \( -name '*.rst' -o -name '*.bin' \) -delete
 st "$bn $s $a done: $(tail -2 run.log | head -1 | cut -c1-170)"; }
Z0="rad_vet/time_scheme=sdirk2 rad_vet/clean_retry_budget=true"
ZA="rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false rad_vet/flux_cone=false rad_vet/lz_spin=false"
keys() { case $1 in bsg) echo "$KC $KGPU time/tlim=1e5 time/nlim=100000 $OFF";; m35mms) echo "time/tlim=3000 time/nlim=100000 $OFF output9/dt=1e30";; t9l62) echo "time/tlim=5e4 time/nlim=100000 $OFF output9/dt=1e30";; m35zams) echo "$Z0 time/tlim=700 time/nlim=100000 $OFF output9/dt=1e30";; esac; }
akeys() { [ $1 = m35zams ] && echo "rad_vet/hrflux=true $ZA" || echo "rad_vet/hrflux=true"; }
st "binary A: m35mms/t9l62/m35zams dropped (ADDENDUM 2)"
if grep -q "GATE PASS hrfC" $X/bldC.out; then for s in bsg m35mms t9l62 m35zams; do run athena_hrfC_a60f85cb3 $s T $(keys $s); run athena_hrfC_a60f85cb3 $s A $(keys $s) $(akeys $s); run athena_hrfC_a60f85cb3 $s C $(keys $s) $(akeys $s) rad_vet/hrflux_rays_td=true; done; else st "binary C: no gate pass, skipped"; fi
st "ALL DONE"

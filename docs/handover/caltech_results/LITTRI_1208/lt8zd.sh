#!/bin/bash
# lt8zd.sh (TASK 08zd, reordered and shortened per 08zf: c1, b, a (1-GPU decks concurrent), c2; +2 / +1+1; guard 12-07 21:10): littri aed970ba5 (LT) vs reference 20de0531f (REF) on 9587085 (hpc-sm-02-04), LOGIN-shell script, direct srun --overlap steps, serial
# (a) panel as 08v (bsg_sp/deckL/m35mms 1 H200, t9l62 4 H200, 30 cyc, no keys), LT + REF
# (b) LT prod rst t9l62.00004 (N 12533) / m35mms.00002 (N 26465): a = +2 straight, b1 = +1 with the final rst, b2 = restart from it +1 (08zf) (4 H200, prod deck, launcher env)
# (c1) LT + REF, both stars: as (b) with time/dt_retry=true time/dt_retry_force_cycle=N+1 time/dt_retry_force_fac=1.0 on every command line (08zf)
# (c2) LT + REF, t9l62: as (b) with time/dt_retry=true rad_vet/dbg_inf=N+1 (08zf)
# (d) skipped (see below)
# written rsts deleted after each pair; hardlinked inputs in cprod_1208/rst kept. Removed-key deck lines dropped as in ct8v.sh (dropped.txt)
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
Y=$J/lt_1208; D=$J/prodaudit_1206/decks; HJ=9587085; ND=hpc-sm-02-04; BD=$J/wt_orion1121/bin; HO=$J/wt_bsgnote1101/docs/handover
declare -A BN=([LT]=athena_hrfLT_aed970ba5 [REF]=athena_hrfCT_20de0531f)
st() { echo "$(date '+%F %T') $*" >> $Y/status; }
DL=$(date -d "2026-12-07 21:10" +%s)   # TASK 08zf: report by 21:30 PST 12-07
ck() { [ $(date +%s) -gt $DL ] && { st "guard: 12-07 21:10 passed (08zf report deadline 21:30): STOP before the next run"; exit 2; }; }
. $J/benchx_1205/keys.txt
OFF="output2/dt=1e30 output3/dt=1e30 output6/dt=1e30 output7/dt=1e30"
st "LT8ZD waiter start pid $$: waiting for BLD2 DONE"
grep -q "GATE PASS hrfLT:" $Y/bld.out || { st "guard: hrfLT gate not PASS: STOP"; exit 1; }   # 08zh: LT runs start at once; REF waits for BLD2 below
r=$(squeue -h -j $HJ -o '%T %N'); [ "$r" = "RUNNING $ND" ] || { st "guard: holder $HJ is '$r': STOP"; exit 1; }
st "LT8ZD start"
run1() { local d=$1 ng=$2 mem=$3 B=$4; shift 4; cd $d; local i rc dk=$d/deck.athinput
  for i in 1 2 3 4 5 6 7 8 9; do
    srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 90 -J lt_smi nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 500 ${DEV:+-i $DEV} > smi.txt 2>/dev/null & local SP=$!
    echo "T0 $(date +%s.%N) try $i" >> run.log
    OMPI_MCA_io=romio321 srun --overlap --jobid=$HJ -w $ND -N1 -n$ng -c4 --mem=$mem --gres=gpu:nvidia_h200:$([ -n "$DEV" ] && echo 4 || echo $ng) --mpi=pmix -t 90 -J lt_run${DEV:+_g$DEV} env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 ${DEV:+CUDA_VISIBLE_DEVICES=$DEV} $B "$@" -d $d < /dev/null > log 2>&1; rc=$?
    kill $SP 2>/dev/null
    local f=$(grep -m1 -A1 '### FATAL' log | tr '\n' ' '); local k=$(echo "$f" | grep -oE '<[a-z_0-9]+/[a-z_0-9]+>' | head -1 | tr -d '<>')
    if [ -n "$f" ] && [ -n "$k" ] && ! grep -q '^elapsed=' log && grep -qE "^[[:space:]]*${k#*/}[[:space:]]*=" $dk; then
      echo "$d: dropped '$(grep -m1 -E "^[[:space:]]*${k#*/}[[:space:]]*=" $dk | cut -c1-120)' ($k)" >> $Y/dropped.txt
      sed -i -E "0,/^[[:space:]]*${k#*/}[[:space:]]*=/{/^[[:space:]]*${k#*/}[[:space:]]*=/d}" $dk; mv log log.try$i; continue; fi
    break; done
  echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c DT_RETRY log) SEGV $(grep -ciE 'segmentation|signal 11|SIGSEGV' log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
  find $d -name '*.bin' -delete; }
okeys() { local K=""; for o in $(awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o}' $1); do K="$K $o/dt=1e30"; done; echo $K; }
# (a) TASK 08zf: the three 1-GPU decks concurrently (one GPU each, CUDA_VISIBLE_DEVICES 0/1/2 in a 4-GPU-visible step, 60G host each: 1-GPU RSS <= 23 GB in 08p), then t9l62 on 4 GPUs; REF set then LT set
pkeys() { case $1 in bsg_sp) echo "$KGPU time/tlim=1e30 time/nlim=30 $OFF";; deckL) echo "$KC $KGPU time/tlim=1e30 time/nlim=30 $OFF";; m35mms|t9l62) echo "time/tlim=1e30 time/nlim=30 $OFF output9/dt=1e30";; esac; }
aone() { local s=$1 a=$2 ng=$3 mem=$4 dev=$5; local d=$Y/a/$s/$a; rm -rf $d; mkdir -p $d; [ $a = LT ] && [ -f $Y/a/$s/REF/deck.athinput ] && cp $Y/a/$s/REF/deck.athinput $d/ || { case $s in bsg_sp|deckL) cp $D/bsg.athinput $d/deck.athinput;; *) cp $D/$s.athinput $d/deck.athinput;; esac; }
  echo "$(date '+%F %T') (a) $s $a ${BN[$a]} BIN $(cut -c1-32 $BD/${BN[$a]}.md5) prov $(head -1 $BD/${BN[$a]}.prov) ngpu $ng ${dev:+DEV $dev (3 decks concurrent)} K: time/ndiag=1 $(pkeys $s)" > $d/run.log
  st "(a) $s $a start"; DEV=$dev run1 $d $ng $mem $BD/${BN[$a]} -i deck.athinput time/ndiag=1 $(pkeys $s); find $d -name '*.rst' -delete
  st "(a) $s $a done: $(tail -1 $d/run.log | cut -c1-170)"; }
apanel() { for a in REF LT; do ck; k=0; for s in bsg_sp deckL m35mms; do aone $s $a 1 60G $k & k=$((k+1)); done; wait; ck; aone t9l62 $a 4 400G ""; done; }
# rst pairs: rpair CASE ARM STAR EXTRA...
rpair() { local c=$1 a=$2 s=$3; shift 3; local X="$*" R N B=$BD/${BN[$a]}   # fixed 18:3x: was ${BN[$2]} after shift 3 (empty binary, rc 126)
  [ -x $B ] || { st "guard: ($c) $s $a: binary $B not executable, skipped"; return; }
  case $s in t9l62) R=$J/cprod_1208/rst/t9l62/t9l62.00004.rst; N=12533;; m35mms) R=$J/cprod_1208/rst/m35mms/m35mms.00002.rst; N=26465;; esac
  X=${X//N+1/$((N+1))}
  local base=$Y/$c/$s/$a; rm -rf $base; mkdir -p $base/a $base/b1 $base/b2; cp $J/cprod_1208/rst/$s/${s}_C.athinput $base/a/deck.athinput
  ( . /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.2.1-gcc-11.3.1-sdqrj2e hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1   # as prodc_1207/launcher.sh
    ck; echo "$(date '+%F %T') ($c) $s $a straight +2 BIN $(cut -c1-32 $B.md5) rst $R X: $X" > $base/a/run.log; st "($c) $s $a straight start"
    run1 $base/a 4 440G $B -r $R -i deck.athinput time/nlim=$((N+2)) time/ndiag=1 job/final_restart=false $(okeys $base/a/deck.athinput) $X; st "($c) $s $a straight done: $(tail -1 $base/a/run.log | cut -c1-170)"
    cp $base/a/deck.athinput $base/b1/; cp $base/a/deck.athinput $base/b2/
    ck; echo "$(date '+%F %T') ($c) $s $a +1 with the final rst BIN $(cut -c1-32 $B.md5) rst $R X: $X" > $base/b1/run.log; st "($c) $s $a b1 start"
    run1 $base/b1 4 440G $B -r $R -i deck.athinput time/nlim=$((N+1)) time/ndiag=1 $(okeys $base/a/deck.athinput) $X; st "($c) $s $a b1 done: $(tail -1 $base/b1/run.log | cut -c1-170)"
    local R2=$(ls -t $base/b1/rst/*.rst 2>/dev/null | head -1)
    if [ -n "$R2" ]; then ck; echo "$(date '+%F %T') ($c) $s $a restart +1 from $R2 BIN $(cut -c1-32 $B.md5) X: $X" > $base/b2/run.log; st "($c) $s $a b2 start"
      run1 $base/b2 4 440G $B -r $R2 -i deck.athinput time/nlim=$((N+2)) time/ndiag=1 job/final_restart=false $(okeys $base/a/deck.athinput) $X; st "($c) $s $a b2 done: $(tail -1 $base/b2/run.log | cut -c1-170)"
    else st "guard: ($c) $s $a: b1 wrote no rst, b2 skipped"; fi
    find $base -name '*.rst' -delete )
  st "($c) $s $a: written rsts deleted"; }
# TASK 08zh order: c1 LT, b LT, (REF build) c1 REF, a, c2 (stop where the 21:10 guard hits); straight +2 vs +1 / rst / restart +1, forced retry / fallback at N+1 = the first step after the new restart
for s in t9l62 m35mms; do rpair c1 LT $s time/dt_retry=true time/dt_retry_force_cycle=N+1 time/dt_retry_force_fac=1.0; done
st "(c1 LT) DONE"
for s in t9l62 m35mms; do rpair b LT $s; done
st "(b) DONE"
until grep -q "BLD2 DONE" $Y/bld.out 2>/dev/null; do ck; sleep 30; done
grep -q "GATE PASS hrfCT:" $Y/bld.out || { st "guard: hrfCT (20de0531f) gate not PASS: STOP"; exit 1; }
for s in t9l62 m35mms; do rpair c1 REF $s time/dt_retry=true time/dt_retry_force_cycle=N+1 time/dt_retry_force_fac=1.0; done
st "(c1 REF) DONE"
. $Y/lt2.inc
apanel
st "(a) DONE"
for a in LT REF; do rpair c2 $a t9l62 time/dt_retry=true rad_vet/dbg_inf=N+1; done
st "(c2) DONE"
# (d) skipped: the only ws66/drag decks on disk (docs/handover/beams-1110/decks/ws66.athinput, task_1117_stag2_gpu1/decks/s3_drag.athinput) use pgen_name = rad_m1_beam, which this source tree does not have; no star_vet ws66 x2 / bench drag deck found
st "(d) skipped: no ws66 x2 / bench drag deck for this binary on disk (the beams-1110 / task_1117 decks use pgen rad_m1_beam, absent from the source)"
st "LT8ZD ALL DONE"

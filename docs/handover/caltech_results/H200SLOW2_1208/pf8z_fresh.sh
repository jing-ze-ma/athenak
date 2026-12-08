#!/bin/bash
# pf8z_fresh.sh (TASK 08z, rerun of fresh runs 3 and 4: the first try FATALed on the unread command-line key job/final_restart); from pf8z.sh: VET_VGD_SHELL_PREFETCH P1/P0/P2 on 9587085 (hpc-sm-02-04), LOGIN-shell script, direct srun --overlap steps, serial; after ct8v.sh (08v)
# run1 t9l62 rst 00002 (cycle 5986) -> 6006, 4 H200, prod deck/launcher env; run2 m35mms rst 00002 (cycle 26465) -> 26485, same; run3 bsg_sp fresh 30 cyc 1 H200; run4 m35mms fresh 30 cyc 1 H200
# order (deadline priority): A run1, A run3, B run1, B run3 (kernel timer rank 0), A run2, A run4. No outputs, final_restart=false. Removed-key deck lines dropped as in ct8v.sh (listed in dropped.txt)
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
Y=$J/pf_1208; D=$J/prodaudit_1206/decks; HJ=9587085; ND=hpc-sm-02-04; BD=$J/wt_orion1121/bin; WPID=1588158; KT=$J/cprod_1208/h200slow/kt_wrap.sh
declare -A BN=([P1]=athena_hrfPF1_8a3a4ac4e [P0]=athena_hrfPF0_2e15cd166 [P2]=athena_hrfPF2_1f20d6272)
st() { echo "$(date '+%F %T') $*" >> $Y/status; }
DL=$(date -d "2026-12-08 09:30" +%s)
ck() { [ $(date +%s) -gt $DL ] && { st "guard: 12-08 09:30 passed (9587085 free by 10:30): STOP before the next run"; exit 2; }; }
. $J/benchx_1205/keys.txt
OFF="output2/dt=1e30 output3/dt=1e30 output6/dt=1e30 output7/dt=1e30"
st "PF8Z FRESH rerun pid $$ (runs 3/4 without job/final_restart)"
while kill -0 $WPID 2>/dev/null; do ck; sleep 60; done
until grep -q "BLD3 DONE" $Y/bld.out 2>/dev/null; do ck; sleep 60; done
for a in P1 P0 P2; do t=hrfPF${a#P}; grep -q "GATE PASS $t:" $Y/bld.out || { st "guard: $t gate not PASS: STOP"; exit 1; }; done
H=$J/orion_runs_1121/h200chk; for f in bsg3d.hydro.hst bsg3d.user.hst; do st "gate hst $f: P0=P1 $(cmp -s $H/GATE_hrfPF0/a/$f $H/GATE_hrfPF1/a/$f && echo SAME || echo DIFF), P2=P1 $(cmp -s $H/GATE_hrfPF2/a/$f $H/GATE_hrfPF1/a/$f && echo SAME || echo DIFF), CT(08v)=P1 $(cmp -s $H/GATE_hrfCT/a/$f $H/GATE_hrfPF1/a/$f && echo SAME || echo DIFF)"; done
r=$(squeue -h -j $HJ -o '%T %N'); [ "$r" = "RUNNING $ND" ] || { st "guard: holder $HJ is '$r': STOP"; exit 1; }
st "PF8Z start"
# one run with the removed-key drop loop; deck copy $d/deck.athinput
run1() { local d=$1 ng=$2 mem=$3 W=$4; shift 4; cd $d; local i rc dk=$d/deck.athinput
  for i in 1 2 3 4 5 6 7 8 9; do
    srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 90 -J pf_smi nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 500 > smi.txt 2>/dev/null & local SP=$!
    echo "T0 $(date +%s.%N) try $i" >> run.log
    OMPI_MCA_io=romio321 srun --overlap --jobid=$HJ -w $ND -N1 -n$ng -c4 --mem=$mem --gres=gpu:nvidia_h200:$ng --mpi=pmix -t 90 -J pf_run env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $W "$@" -d $d < /dev/null > log 2>&1; rc=$?
    kill $SP 2>/dev/null
    local f=$(grep -m1 -A1 '### FATAL' log | tr '\n' ' '); local k=$(echo "$f" | grep -oE '<[a-z_0-9]+/[a-z_0-9]+>' | head -1 | tr -d '<>')
    if [ -n "$f" ] && [ -n "$k" ] && ! grep -q '^elapsed=' log && grep -qE "^[[:space:]]*${k#*/}[[:space:]]*=" $dk; then
      echo "$d: dropped '$(grep -m1 -E "^[[:space:]]*${k#*/}[[:space:]]*=" $dk | cut -c1-120)' ($k)" >> $Y/dropped.txt
      sed -i -E "0,/^[[:space:]]*${k#*/}[[:space:]]*=/{/^[[:space:]]*${k#*/}[[:space:]]*=/d}" $dk; mv log log.try$i; continue; fi
    break; done
  echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c DT_RETRY log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
  find $d \( -name '*.bin' -o -name '*.rst' \) -delete; }
okeys() { local K=""; for o in $(awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o}' $1); do K="$K $o/dt=1e30"; done; echo $K; }
# arun PASS RUN ARM
arun() { local p=$1 n=$2 a=$3 B=$BD/${BN[$3]} d=$Y/$1/run$2/$3 W=""; [ $p = B ] && W=$KT; rm -rf $d; mkdir -p $d
  local src=$Y/A/run$n/P1/deck.athinput; [ $p$a = AP1 ] && src=""   # every arm after pass A P1 reuses its cleaned deck
  case $n in
   1|2) local s R C0; [ $n = 1 ] && { s=t9l62; R=$J/panel_c42_1207/rstchk/t9l62/t9l62.00002.rst; C0=5986; } || { s=m35mms; R=$J/cprod_1208/rst/m35mms/m35mms.00002.rst; C0=26465; }
        [ -n "$src" ] && [ -f $src ] && cp $src $d/deck.athinput || cp $J/cprod_1208/rst/$s/${s}_C.athinput $d/deck.athinput
        echo "$(date '+%F %T') pass $p run $n ($s rst) arm $a ${BN[$a]} BIN $(cut -c1-32 $B.md5) prov $(head -1 $B.prov) rst $R nlim $((C0+20)) ${W:+tool kp_kernel_timer rank 0}" > $d/run.log; st "pass $p run$n $a start"
        ( . /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.2.1-gcc-11.3.1-sdqrj2e hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
          run1 $d 4 440G "$W" $B -r $R -i deck.athinput time/nlim=$((C0+20)) time/ndiag=1 job/final_restart=false $(okeys $d/deck.athinput) );;
   3|4) local s; [ $n = 3 ] && s=bsg || s=m35mms
        [ -n "$src" ] && [ -f $src ] && cp $src $d/deck.athinput || cp $D/$s.athinput $d/deck.athinput
        local K="time/ndiag=1 time/tlim=1e30 time/nlim=30 $OFF"   # no job/final_restart: a fresh run reads it only at finalize, so naming it FATALs at cycle 0 as unread (first pf8z try); the final rst is deleted; [ $n = 3 ] && K="$KGPU $K" || K="$K output9/dt=1e30"
        echo "$(date '+%F %T') pass $p run $n ($s fresh, 1 H200; run 3 = bsg_sp = bsg deck + KGPU) arm $a ${BN[$a]} BIN $(cut -c1-32 $B.md5) prov $(head -1 $B.prov) K: $K ${W:+tool kp_kernel_timer rank 0}" > $d/run.log; st "pass $p run$n $a start"
        run1 $d 1 200G "$W" $B -i deck.athinput $K;;
  esac
  st "pass $p run$n $a done: $(tail -1 $d/run.log | cut -c1-170)"; }
for x in "A 3" "B 3" "A 4"; do set -- $x; for a in P1 P0 P2; do ck; arun $1 $2 $a; done; done
st "PF8Z FRESH DONE"

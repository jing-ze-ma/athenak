#!/bin/bash
# rc.sh (TASK 09q): RC GPU checks on the freed holders 9587072 (hpc-sm-02-05, t9l62) / 9587073 (hpc-sm-02-09, m35zams); LOGIN-shell script, direct srun --overlap steps (never nested)
#  build C trunk 11e03bfd2 (08zd recipe) as a CPU step in the first freed holder, gate tiny_bsg_rel6_T 3.718e-11; old trunk = existing athena_r38_510d9111c (gate 3.722e-11)
#  Table 1 (C vs old trunk, 30 cycles, arms C T T C serial per deck, device-only peak via Kokkos Tools memory-usage (Cuda space high water), steady s/cycle over cycles 2..29):
#    lane A (first freed holder): bsg_sp (GPU 0) and m35mms (GPU 1) concurrently, 1 H200 each; lane B (other holder): deckL 4 H200, then t9l62 4 H200 (too big for 1 H200: ~4 x 97 GB)
#    C decks: m35mms/t9l62 = ctrunk_1208 swap decks; bsg_sp/deckL = prodaudit bsg (+KGPU, +KC) with newton_conv_max=1e-7 (removed-key lines dropped on FATAL); T decks = prodaudit decks as in 08s/lb44 (no hrflux keys)
#  Table 2 (fresh rehearsal on 11e03bfd2, swap decks, 50 cycles from the fresh_prod_1120 ICs, 4 H200): lane A bsg (derived bsg_C_trunk), m35mms; lane B t9l62, m35zams
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
R=$J/rcgpu_1208; D=$J/prodaudit_1206/decks; BD=$J/wt_orion1121/bin; MU=$J/cprod_1208/kt_install/lib64/libkp_memory_usage.so
CB=athena_ctrunk_11e03bfd2; TB=athena_r38_510d9111c
st() { echo "$(date '+%F %T') $*" >> $R/status; }
. $J/benchx_1205/keys.txt
OFF="output2/dt=1e30 output3/dt=1e30 output6/dt=1e30 output7/dt=1e30"
declare -A NODE=([9587072]=hpc-sm-02-05 [9587073]=hpc-sm-02-09) STAR=([9587072]=t9l62 [9587073]=m35zams)
free() { local h=$1; [ -f $J/prodc_1207/${STAR[$h]}/ENDED ] && [ "$(squeue -h -j $h -o %T)" = RUNNING ] && ! squeue -h -s -j $h -o %j | grep -q '^pc_'; }
st "RC waiter start pid $$: waiting for 9587072 / 9587073 to be freed (prodc_1207/{t9l62,m35zams}/ENDED, no pc_ steps)"
HA=""; while [ -z "$HA" ]; do for h in 9587072 9587073; do free $h && { HA=$h; break; }; done; [ -z "$HA" ] && sleep 120; done
HB=$([ $HA = 9587072 ] && echo 9587073 || echo 9587072); NA=${NODE[$HA]}; NB=${NODE[$HB]}
st "holder A = $HA ($NA) free; build there"
WT=ctrunk2 CMX= GDECK=$J/cprod_1208/gate_rel6_T.athinput GREF=3.718e-11 $R/bxc4.sh ctrunk 11e03bfd2 $HA $NA 24 $HA $NA > $R/bld.out 2>&1
[ -f $BD/$CB.prov ] && echo "08zd recipe, rev defaults (Hopper LB 2, PREFETCH 2); CMAKE_CXX_FLAGS=-ffp-contract=off" >> $BD/$CB.prov
grep -q "GATE PASS ctrunk:" $R/bld.out || { st "guard: ctrunk 11e03bfd2 gate not PASS: STOP ($(grep -E 'GATE|FAIL' $R/bld.out | cut -c1-150))"; exit 1; }
st "C trunk: $(grep -E 'BUILD_OK|GATE PASS' $R/bld.out | tr '\n' ' ' | cut -c1-300)"
# one run: rrun HOLDER NODE DIR NG DEV MEM BIN DECKSRC ARGS... (drop loop for removed keys; memory-usage tool on every rank)
rrun() { local H=$1 N=$2 d=$3 ng=$4 dev=$5 mem=$6 B=$BD/$7 src=$8; shift 8; rm -rf $d; mkdir -p $d; cp $src $d/deck.athinput; cd $d; local i rc dk=$d/deck.athinput
  echo "$(date '+%F %T') $(basename $B) BIN $(cut -c1-32 $B.md5) prov $(head -1 $B.prov) holder $H $N ngpu $ng ${dev:+DEV $dev} deck $src md5 $(md5sum < $dk | cut -c1-8) K: $*" > run.log
  for i in 1 2 3 4 5 6 7 8 9; do
    echo "T0 $(date +%s.%N) try $i" >> run.log; rm -f *.memspace_usage
    OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n$ng -c4 --mem=$mem --gres=gpu:nvidia_h200:$([ -n "$dev" ] && echo 4 || echo $ng) --mpi=pmix -t 120 -J rc_run env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 KOKKOS_TOOLS_LIBS=$MU ${dev:+CUDA_VISIBLE_DEVICES=$dev} $B -i deck.athinput "$@" -d $d < /dev/null > log 2>&1; rc=$?
    local f=$(grep -m1 -A1 '### FATAL' log | tr '\n' ' '); local k=$(echo "$f" | grep -oE '<[a-z_0-9]+/[a-z_0-9]+>' | head -1 | tr -d '<>')
    if [ -n "$f" ] && [ -n "$k" ] && ! grep -q '^elapsed=' log && grep -qE "^[[:space:]]*${k#*/}[[:space:]]*=" $dk; then
      echo "$d: dropped '$(grep -m1 -E "^[[:space:]]*${k#*/}[[:space:]]*=" $dk | cut -c1-120)' ($k)" >> $R/dropped.txt
      sed -i -E "0,/^[[:space:]]*${k#*/}[[:space:]]*=/{/^[[:space:]]*${k#*/}[[:space:]]*=/d}" $dk; mv log log.try$i; continue; fi
    break; done
  echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c DT_RETRY log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
  find $d \( -name '*.rst' -o -name '*.bin' \) -delete
  st "$(echo $d | sed "s#$R/##") done: $(tail -1 run.log | cut -c1-160)"; }
t1keys() { case $1 in bsg_sp) echo "$KGPU";; deckL) echo "$KC $KGPU";; *) echo "output9/dt=1e30";; esac; }
t1deck() { case $1:$2 in bsg_sp:*|deckL:*) echo $D/bsg.athinput;; m35mms:C|t9l62:C) echo $R/decks/${1}_C_trunk.athinput;; *:T) echo $D/$1.athinput;; esac; }
t1lane() { local H=$1 N=$2 s=$3 ng=$4 dev=$5 mem=$6 j=0
  for a in C T T C; do j=$((j+1)); local B=$([ $a = C ] && echo $CB || echo $TB) X=""; [ $a = C ] && X="rad_m1/newton_conv_max=1e-7"
    [ $a = C ] && { [ $s = m35mms ] || [ $s = t9l62 ]; } && X=""   # the swap decks name it already
    st "T1 $s $j$a start"; rrun $H $N $R/t1/$s/$j$a $ng "$dev" $mem $B $(t1deck $s $a) $(t1keys $s) time/nlim=30 time/tlim=1e30 time/ndiag=1 $OFF $X; done; }
t2run() { local H=$1 N=$2 s=$3; st "T2 $s start"
  rrun $H $N $R/t2/$s 4 "" 440G $CB $R/decks/${s}_C_trunk.athinput time/nlim=50 time/tlim=1e30 time/ndiag=1 $(awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o"/dt=1e30"}' $R/decks/${s}_C_trunk.athinput); }
laneA() { ( t1lane $HA $NA bsg_sp 1 0 60G ) & ( t1lane $HA $NA m35mms 1 1 60G ) & wait; st "laneA T1 DONE"; t2run $HA $NA bsg; t2run $HA $NA m35mms; st "laneA DONE"; }
laneB() { st "lane B waiting for holder $HB"; local w=0; until free $HB; do sleep 120; w=$((w+120)); [ $w = 7200 ] && st "NOTE: holder $HB not free after 2 h"; done
  st "holder B = $HB ($NB) free"; t1lane $HB $NB deckL 4 "" 440G; t1lane $HB $NB t9l62 4 "" 440G; st "laneB T1 DONE"; t2run $HB $NB t9l62; t2run $HB $NB m35zams; st "laneB DONE"; }
laneA & laneB & wait
st "RC ALL DONE"

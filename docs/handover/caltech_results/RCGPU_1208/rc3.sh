#!/bin/bash
# rc3.sh (TASK 09v; from rc2.sh) (TASK 09q + 09s: C arms use the LATEST origin/vet-hrflux-prod at each row start; per-sha build athena_ctrunk_<sha9>; from rc.sh) (TASK 09q): RC GPU checks on the freed holders 9587072 (hpc-sm-02-05, t9l62) / 9587073 (hpc-sm-02-09, m35zams); LOGIN-shell script, direct srun --overlap steps (never nested)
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
st "RC3 start pid $$ (TASK 09v: Table 3 prod-res C vs T + 2 h rehearsal, C trunk ca15db31d fixed)"
HA=9587073; HB=9587072; NA=${NODE[$HA]}; NB=${NODE[$HB]}; SHA=ca15db31d; CB=athena_ctrunk_$SHA
WT=ctr_$SHA CMX= GDECK=$J/cprod_1208/gate_rel6_T.athinput GREF=3.718e-11 $R/bxc4.sh ctrunk $SHA $HA $NA 24 $HA $NA > $R/bld_$SHA.out 2>&1
[ -f $BD/$CB.prov ] && echo "08zd recipe, rev defaults (Hopper LB 2, PREFETCH 2); CMAKE_CXX_FLAGS=-ffp-contract=off" >> $BD/$CB.prov
grep -q "GATE PASS ctrunk:" $R/bld_$SHA.out || { st "guard: $SHA gate not PASS: STOP"; exit 1; }
st "C trunk $SHA: $(grep -E 'BUILD_OK|GATE PASS' $R/bld_$SHA.out | tr '\n' ' ' | cut -c1-260)"
# one run: rrun HOLDER NODE DIR NG DEV MEM BIN DECKSRC ARGS... (drop loop for removed keys; memory-usage tool on every rank)
rrun() { local H=$1 N=$2 d=$3 ng=$4 dev=$5 mem=$6 B=$BD/$7 src=$8; shift 8; rm -rf $d; mkdir -p $d; cp $src $d/deck.athinput; cd $d; local i rc dk=$d/deck.athinput
  echo "$(date '+%F %T') $(basename $B) BIN $(cut -c1-32 $B.md5) prov $(head -1 $B.prov) holder $H $N ngpu $ng ${dev:+DEV $dev} deck $src md5 $(md5sum < $dk | cut -c1-8) K: $*" > run.log
  for i in 1 2 3 4 5 6 7 8 9; do
    echo "T0 $(date +%s.%N) try $i" >> run.log; rm -f *.memspace_usage
    OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n$ng -c4 --mem=$mem --gres=gpu:nvidia_h200:$([ -n "$dev" ] && echo 4 || echo $ng) --mpi=pmix -t ${TLIM:-150} -J rc_run env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 KOKKOS_TOOLS_LIBS=$MU ${dev:+CUDA_VISIBLE_DEVICES=$dev} $B -i deck.athinput "$@" -d $d < /dev/null > log 2>&1; rc=$?
    local f=$(grep -m1 -A1 '### FATAL' log | tr '\n' ' '); local k=$(echo "$f" | grep -oE '<[a-z_0-9]+/[a-z_0-9]+>' | head -1 | tr -d '<>')
    if [ -n "$f" ] && [ -n "$k" ] && ! grep -q '^elapsed=' log && grep -qE "^[[:space:]]*${k#*/}[[:space:]]*=" $dk; then
      echo "$d: dropped '$(grep -m1 -E "^[[:space:]]*${k#*/}[[:space:]]*=" $dk | cut -c1-120)' ($k)" >> $R/dropped.txt
      sed -i -E "0,/^[[:space:]]*${k#*/}[[:space:]]*=/{/^[[:space:]]*${k#*/}[[:space:]]*=/d}" $dk; mv log log.try$i; continue; fi
    break; done
  echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c DT_RETRY log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
  find $d \( -name '*.rst' -o -name '*.bin' \) -delete
  st "$(echo $d | sed "s#$R/##") done: $(tail -1 run.log | cut -c1-160)"; }
Z0="rad_vet/time_scheme=sdirk2 rad_vet/clean_retry_budget=true"
# Table 3: prod-res, 4 H200, fresh ICs, 30 cycles, C T T C. C = ca15db31d + swap decks; T = r38 + prodaudit decks with the panel keys (bsg = deckL: +KC +KGPU; m35zams +Z0)
tdeck() { case $1 in bsg) echo $D/bsg.athinput;; *) echo $D/$1.athinput;; esac; }
tkeys() { case $1 in bsg) echo "$KC $KGPU";; m35zams) echo "$Z0 output9/dt=1e30";; *) echo "output9/dt=1e30";; esac; }
okeys() { awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o"/dt=1e30"}' $1; }
t3row() { local H=$1 N=$2 s=$3 j=0; st "T3 $s start (C $SHA)"
  for a in C T T C; do j=$((j+1))
    if [ $a = C ]; then rrun $H $N $R/t3/$s/$j$a 4 "" 440G $CB $R/decks/${s}_C_trunk.athinput time/nlim=30 time/tlim=1e30 time/ndiag=1 $(okeys $R/decks/${s}_C_trunk.athinput)
    else rrun $H $N $R/t3/$s/$j$a 4 "" 440G $TB $(tdeck $s) $(tkeys $s) time/nlim=30 time/tlim=1e30 time/ndiag=1 $OFF; fi; done; st "T3 $s DONE"; }
# 2 h rehearsal: fresh IC, C binary + swap deck, no bin/rst outputs, nlim -1; a STOP file in the run dir after 7200 s stops it gracefully (its final rst is deleted)
rehearse() { local H=$1 N=$2 s=$3 d=$R/reh/$3; st "REH $s start"
  ( sleep 7200; touch $d/STOP ) & local TP=$!
  rrun $H $N $d 4 "" 440G $CB $R/decks/${s}_C_trunk.athinput time/nlim=-1 time/tlim=1e30 time/ndiag=1 $(okeys $R/decks/${s}_C_trunk.athinput)
  kill $TP 2>/dev/null; rm -f $d/STOP; find $d -name '*.rst' -delete; st "REH $s DONE"; }
laneA() { t3row $HA $NA bsg; t3row $HA $NA m35mms; st "laneA T3 DONE"; rehearse $HA $NA bsg; rehearse $HA $NA m35mms; st "laneA DONE"; }
laneB() { t3row $HB $NB t9l62; t3row $HB $NB m35zams; st "laneB T3 DONE"; rehearse $HB $NB t9l62; rehearse $HB $NB m35zams; st "laneB DONE"; }
laneA & laneB & wait
st "RC3 ALL DONE"
exit 0
st "RC ALL DONE"

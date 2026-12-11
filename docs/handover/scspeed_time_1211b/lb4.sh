#!/bin/bash
# lb4.sh DECKDIR FP OUT BASE NEWL NEWH PATCH(t9|bsr|bsl): one srun per arm (LAUNCH), s/cycle over cycles 4-19, 3 rounds of 4 arms in turn:
#   c = trunk foot (BASE) | b = new SC (BASE) | l = new SC, levers 2 + FS (NEWL = NEW built with -DSCSPEED_KH=0) | h = new SC, levers 1 (HYB) + 2 + FS (NEWH).
#   Rule: b, l, h give the same files.  APPS: command printing the arm GPU's compute-app count (empty: none).
D=$1; FP=$2; OUT=$3/$7; B=$4; L=$5; H=$6; P=$7; O=rad_vet/ray_foot=overlap; mkdir -p $OUT; OUT=$(cd $OUT && pwd)
case $P in
t9) f=t9; A=;;
bsr) f=bsg_nolayers; A="mesh/nx2=64 mesh/nx3=128 mesh/x2min=1.4398966328953220 mesh/x2max=1.7016960206944713 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx1=256 meshblock/nx2=64 meshblock/nx3=128";;
bsl) f=bsg_layers; A="mesh/nx2=128 mesh/nx3=128 mesh/x2min=1.3089969389957472 mesh/x2max=1.8325957145940461 mesh/x3max=0.5235987755982988 mesh/layout_tile=64 meshblock/nx2=64 meshblock/nx3=64";;
*) echo "PATCH t9 | bsr | bsl"; exit 1;;
esac
sed "s#@FP@#$FP#" $D/$f.athinput > $OUT/in.athinput; export OMP_NUM_THREADS=1
arm() { n=$1; b=$2; shift 2; mkdir -p $OUT/$n; cd $OUT/$n; if [ -n "$APPS" ]; then (while sleep 3; do eval "$APPS"; done > apps 2>/dev/null) & w=$!; fi
  timeout 330 $LAUNCH $b -i $OUT/in.athinput time/nlim=20 time/ndiag=1 $A "$@" < /dev/null > log 2>&1; echo "rc=$?" >> log; [ -n "$APPS" ] && { kill $w; wait $w 2>/dev/null; }; sleep 1
  find . -name '*.rst' -delete; (find . -name '*.bin' | sort | xargs -r md5sum; md5sum *.hst) > md5; find . -name '*.bin' -delete
  echo "$n $(grep -a 'elapsed=' log | sed 's/elapsed=//; s/ cycle=/ /; s/ time.*//' | awk '{E[$2+0]=$1} END{if (19 in E) printf "%.4f s/cycle", (E[19]-E[3])/16}') $(tail -n 1 log) files $(md5sum < md5 | cut -c1-8) warn $(grep -ac 'CLEAN WARN\|FATAL' log) apps $(sort -n apps 2>/dev/null | tail -n 1) table $(grep -a 'heads of' log | sed 's/.*heads of [0-9]*: //; s/ MiB.*//')"; }
for q in 1 2 3; do for a in ${ARMS:-c b l h}; do case $a in
  c) arm c$q $B;; b) arm b$q $B $O;; l) arm l$q $L $O;; h) arm h$q $H $O;; esac; done; done; echo LBDONE

#!/bin/bash
# probes.sh ARM: a 3-cycle PF_PROBE run from every rst of the arm, on 9587073 (slow node, no timing); reads, then deletes dumps and rst (the last rst stays)
. /resnick/scratch/jingze/ringstr_1210/com.sh; H=9587073 N=hpc-sm-02-09 a=$1; D=$W/runs/$a; V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean
until grep -qE 'BLD DONE' $C/bld_da.out; do sleep 5; done
while :; do fin=0; grep -qE "ARM $a COMPLETE|STOP" $W/status 2>/dev/null && fin=1; did=0
  for r in $(ls $D/rst/*.rst 2>/dev/null); do b=$(basename $r .rst); [ -e $W/out/$a.$b.txt ] && continue; c=$(python3 $W/rcyc.py $r 2>/dev/null); l=$(grep '^elapsed=' $D/log | tail -1 | sed 's/.*cycle=\([0-9]*\).*/\1/'); [ -n "$c" ] || continue; [ $fin = 1 ] || [ "$l" -gt "$c" ] || continue
    n=p_${a}_$c; go $n $H $N $a $r $((c+3)) 1 output2/dcycle=1 output3/dcycle=1 output2/bin_double=true output3/bin_double=true; rm -f $W/runs/$n/rst/*.rst
    srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=150G --gres=none -t 20 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; python3 rpush.py runs/$n/bin --vett $V; python3 ke.py runs/$n/bin" > $W/out/$a.$b.txt 2>&1; st "PROBE $a cycle $c (+$((c-c0))) READ"; rm -f $W/runs/$n/bin/*.bin; [ "$c" -lt $((c0+1700)) ] && rm -f $r; did=1; done
  [ $fin = 1 ] && [ $did = 0 ] && break; sleep 5; done; st "PROBES $a COMPLETE"

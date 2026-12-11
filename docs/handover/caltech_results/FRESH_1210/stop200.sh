#!/bin/bash
# 09i16: stop each fresh run after cycle 200 (its outputs and the 200 restart are written before cycle 201 starts)
W=/resnick/scratch/jingze/fresh_1210; st() { echo "$(date '+%F %T') $*" >> $W/status; }
stp() { local n=$1; until grep -q '^elapsed=.* cycle=201 ' $W/runs/$n/log 2>/dev/null; do grep -qE 'FATAL' $W/runs/$n/log 2>/dev/null && return; sleep 5; done; sleep 20
 for p in $(ps -u $USER -o pid,args | awk -v j="fr_$n" '$2=="srun" && $0 ~ ("-J " j " ") {print $1}'); do kill $p; done; st "$n STOPPED at 200 (09i16): rst $(ls $W/runs/$n/rst | tr '\n' ' ')"; }
stp t9T & stp t9F & wait; st "STOP200 DONE"
